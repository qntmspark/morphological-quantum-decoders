"""Verify and archive optimal toric observations and weighted conflict covers."""

import argparse
import csv
from itertools import combinations
import json
from pathlib import Path
import tomllib

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from mqd.observation import minimum_outgoing_mask, toric_masks


def costs(distance):
    """Compute an independent metric by enumerating the nearest periodic lift."""
    coords = [(x, y) for y in range(distance) for x in range(distance)]
    return np.array([
        [min(abs(x - u + i * distance) + abs(y + j * distance)
             for i in (-1, 0, 1) for j in (-1, 0, 1)) for u in (0, 1)]
        for x, y in coords
    ])


def conflicts(dist, budget):
    left, right = dist.T
    return np.nonzero(np.triu(
        (left[:, None] + right <= budget) | (right[:, None] + left <= budget), 1
    ))


def generic_cover(n, edges):
    """Independent binary integer program with one inequality per edge."""
    a, b = edges
    if not len(a):
        return 0
    matrix = coo_matrix((np.ones(2 * len(a)), (np.repeat(np.arange(len(a)), 2),
                        np.column_stack((a, b)).ravel())), shape=(len(a), n)).tocsc()
    result = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
                  constraints=LinearConstraint(matrix, 1, np.inf),
                  options={"mip_rel_gap": 0})
    assert result.success and np.isclose(result.fun, result.mip_dual_bound)
    return round(result.fun)


def brute_relative(dist, budget, exit_cost):
    """Brute-force masks by increasing size, inspecting all admissible destinations."""
    if sum(exit_cost) <= budget:
        return None
    for size in range(len(dist) + 1):
        for observed in combinations(range(len(dist)), size):
            outside = [i for i in range(len(dist)) if i not in observed]
            if all(dist[i, 0] + exit_cost[1] > budget and dist[i, 1] + exit_cost[0] > budget
                   for i in outside) and all(
                min(dist[a, 0] + dist[b, 1], dist[b, 0] + dist[a, 1]) > budget
                for a, b in combinations(outside, 2)
            ):
                return size


def run(output, config):
    rows = []
    atlas = {}
    settings = config["observation"]
    for d in range(3, settings["max_distance"] + 1, 2):
        metric = costs(d)
        for budget in range(d + 1):
            masks = toric_masks(d, budget)
            result = minimum_outgoing_mask(metric[2:], budget)
            size = 2 + len(result.observed)
            expected = (2 * (d // 2 + 1)**2 - 1 if budget == d
                        else max(2, ((budget + 1)**2 + 1) // 2))
            assert size == expected == len(masks["optimized"])
            a, b = conflicts(metric[2:], budget)
            for sites in masks.values():
                assert np.all(np.isin(a + 2, sites) | np.isin(b + 2, sites))
            milp_size = None
            if d in settings["vertex_cover_distances"]:
                milp_size = 2 + generic_cover(len(metric) - 2, (a, b))
                assert size == milp_size
            rows.append((d, budget, len(a), len(masks["symmetric"]),
                         len(masks["asymmetric"]), size, milp_size))
            atlas.setdefault(d, {})[budget] = masks
    with (output / "observation.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("distance", "budget", "conflicts", "symmetric", "asymmetric",
                         "optimized", "integer_program"))
        writer.writerows(rows)
    (output / "masks.json").write_text(json.dumps(atlas, separators=(",", ":")) + "\n", encoding="utf-8", newline="\n")

    rng = np.random.default_rng(config["schedules"]["seed"])
    # The first fixture needs an exceptional shared minimum.
    fixtures = [(np.array([[1., 1.], [2., 2.], [5., 5.]]), 2, (np.inf, np.inf)),
                (np.array([[1., 4.], [4., 1.], [4., 4.]]), 3, (2., 2.)),
                (np.array([[2., 3.]]), 3, (1., 2.))]
    for _ in range(settings["weighted_cases"]):
        dist = rng.integers(1, 12, size=(rng.integers(1, 10), 2)).astype(float)
        dist[rng.random(dist.shape) < .07] = np.inf
        exits = tuple(float(x) if x < 11 else np.inf for x in rng.integers(1, 13, 2))
        fixtures.append((dist, int(rng.integers(0, 19)), exits))
    records = []
    for dist, budget, exits in fixtures:
        expected = brute_relative(dist, budget, exits)
        result = minimum_outgoing_mask(dist, budget, exits)
        actual = None if result is None else len(result.observed)
        assert expected == actual
        if result is not None:
            remaining = np.delete(dist, result.observed, axis=0)
            assert brute_relative(remaining, budget, exits) == 0
        records.append({
            "costs": [[float(x) if np.isfinite(x) else None for x in pair] for pair in dist],
            "budget": budget, "exits": [float(x) if np.isfinite(x) else None for x in exits],
            "cover_size": expected, "observed": None if result is None else result.observed,
            "shared": None if result is None else result.shared_destination,
        })
    (output / "weighted.json").write_text(json.dumps(records, separators=(",", ":")) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(rows)} toric masks, {sum(row[-1] is not None for row in rows)} integer programs, "
          f"{len(records)} brute-force weighted and boundary fixtures")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--config", type=Path, default=Path("configs/v07_validation.toml"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    run(args.output, tomllib.loads(args.config.read_text(encoding="utf-8")))
