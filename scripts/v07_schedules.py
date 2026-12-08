"""Challenge guarded commitments and enumerate the distance-eleven leading class."""

import argparse
import functools
import itertools
import json
import math
from pathlib import Path
import tomllib

import numpy as np

from mqd.commitment import guard_witness
from mqd.locality import GuardedPairs, worst_fault_order
from v06_atlas import bits, optimum_witness, path_fault
from v06_locality import setup


def cuts(d, edges):
    n = d * d
    return int(sum(e < n and e % d == d - 1 for e in edges) % 2
               + 2 * (sum(e >= n and e % n >= n - d for e in edges) % 2))


def matching(d):
    """Independent recursion over possible pairings and every optimum winding."""
    def hop(source, target):
        y, x = divmod(source, d)
        yy, xx = divmod(target, d)
        dx, dy = ((xx - x + d // 2) % d - d // 2, (yy - y + d // 2) % d - d // 2)
        winding = int(not 0 <= x + dx < d) + 2 * int(not 0 <= y + dy < d)
        return abs(dx) + abs(dy), winding

    @functools.lru_cache(maxsize=8000)
    def solve(defects):
        if not defects:
            return 0, frozenset({0})
        u, *rest = defects
        optimum, labels = math.inf, set()
        for i, v in enumerate(rest):
            cost, winding = hop(u, v)
            subcost, options = solve(tuple(rest[:i] + rest[i + 1:]))
            value = cost + subcost
            if value < optimum:
                optimum, labels = value, set()
            if value == optimum:
                labels.update(winding ^ other for other in options)
        return optimum, frozenset(labels)

    return solve


def reconstruct(graph, decoder, solve, syndrome):
    recovery = decoder.decode(syndrome[None, :]).corrections[0]
    assert np.array_equal(graph.syndrome(recovery), syndrome)
    defects = tuple(map(int, np.flatnonzero(syndrome)))
    if len(defects) <= 12:
        distance = math.isqrt(graph.nodes)
        cost, labels = solve(defects)
        assert recovery.sum() == cost and cuts(distance, np.flatnonzero(recovery)) in labels
    else:
        labels = None
    return recovery, labels


def exact_witnesses(d, graph, decoder, solve, guards):
    result = []
    for r, cap in itertools.product(sorted({0, 1, d // 4}), (0, 1, 2, None)):
        order, count = optimum_witness(d, r, cap)
        physical, marks = path_fault(order, count, r)
        if r == 0 and count:
            physical = [(e - 1) % d for e in physical]
            marks = [(e - 1) % d for e in marks]
        error = bits(len(graph.edges), physical)
        syndrome = graph.syndrome(error)
        for method in ("simultaneous", "sequential"):
            prefix = guards[r].predecode(syndrome[None, :], method, cap)[0]
            if count:
                assert set(np.flatnonzero(prefix)) == set(marks)
            tail, labels = reconstruct(graph, decoder, solve, syndrome ^ graph.syndrome(prefix))
            signature = cuts(d, np.flatnonzero(error ^ prefix ^ tail))
            assert signature == 1
            if labels is not None:
                assert {cuts(d, np.flatnonzero(error ^ prefix)) ^ x for x in labels} == {1}
            result.append({"distance":d, "radius":r, "cap":cap, "schedule":method, "weight":order,
                           "physical":physical, "prefix":list(map(int, np.flatnonzero(prefix))),
                           "recovery":list(map(int, np.flatnonzero(prefix ^ tail))), "winding":signature})
    return result


def randomized(d, graph, decoder, solve, guards, settings, rng):
    result = []
    count = len(graph.edges)
    m = d // 2
    cells = [(r, k) for r in guards for k in (1, 2, None)]
    for shot in range(settings["faults_per_distance"]):
        r, cap = cells[shot % len(cells)]
        order = worst_fault_order(d, r, cap)
        weight = max(0, order + (shot % 3) - 1)
        physical = (sorted(rng.sample(range(count), weight)) if shot % 2
                    else sorted(rng.sample(range(d), weight)))
        error = bits(count, physical)
        syndrome = graph.syndrome(error)
        initial = set(guards[r].candidates(syndrome[None, :])[1])
        direct, _ = reconstruct(graph, decoder, solve, syndrome)
        for _ in range(settings["orders_per_fault"]):
            current = syndrome.copy()
            commits = []
            while cap is None or len(commits) < cap:
                eligible = list(map(int, guards[r].candidates(current[None, :])[1]))
                existing = set(np.flatnonzero(current))
                assert set(eligible) == {e for e in initial if set(graph.edges[e]) <= existing}
                if not eligible:
                    break
                mark = rng.choice(eligible)
                commits.append(mark)
                current[graph.edges[mark]] ^= True
            tail, labels = reconstruct(graph, decoder, solve, current)
            prefix = bits(count, commits)
            assert np.array_equal(graph.syndrome(prefix ^ tail), syndrome)
            winding = cuts(d, np.flatnonzero(error ^ prefix ^ tail))
            offset = cuts(d, np.flatnonzero(error ^ prefix))
            winding_options = None if labels is None else sorted(offset ^ x for x in labels)
            if weight < order:
                assert winding == 0 and (winding_options in (None, [0]))
            if 2 * (r + 1) > weight:
                assert (prefix ^ tail).sum() == direct.sum()
            if r >= (m + 1) // 2 and weight <= m + 1:
                assert winding == cuts(d, np.flatnonzero(error ^ direct))
            result.append([d, r, cap, physical, commits, winding, winding_options])
    return result


def arms(d, source, span):
    """All length-span shortest chains out of source in a square lattice."""
    n = d * d
    for steps in itertools.product(range(4), repeat=span):
        if {0, 1} <= set(steps) or {2, 3} <= set(steps):
            continue
        x, y = source, 0
        chain = []
        for step in steps:
            if step < 2:
                xx = (x + (1 if step == 0 else -1)) % d
                chain.append(y * d + (x if step == 0 else xx))
                x = xx
            else:
                yy = (y + (1 if step == 2 else -1)) % d
                chain.append(n + (y if step == 2 else yy) * d + x)
                y = yy
        yield sorted(chain)


def leading(d):
    m = d // 2
    a = (m + 1) // 2
    assert m == 2 * a - 1 and a >= 2
    graph, guard, decoder = setup(d, a - 1)
    solve = matching(d)
    supports = {tuple(sorted(set(left) ^ set(right))) for left, right in
                itertools.product(arms(d, 0, a), arms(d, 1, a))}
    extras, original = [], []
    for support in sorted(supports):
        if len(support) != 2 * a:
            continue
        physical = bits(len(graph.edges), support)
        syndrome = graph.syndrome(physical)
        eligible = list(guard.candidates(syndrome[None, :])[1])
        if 0 not in eligible:
            continue
        prefix = bits(len(graph.edges), [0])
        before, baseline = reconstruct(graph, decoder, solve, syndrome)
        after, forced = reconstruct(graph, decoder, solve, syndrome ^ graph.syndrome(prefix))
        expected = cuts(d, support)
        assert len(baseline) == 1
        assert len(forced) == 1
        if cuts(d, np.flatnonzero(physical ^ prefix ^ after)):
            row = {"physical": support, "winding": cuts(d, np.flatnonzero(physical ^ prefix ^ after))}
            if cuts(d, np.flatnonzero(physical ^ before)):
                original.append(row)
            else:
                assert eligible == [0]
                extras.append(row)
    assert len(extras) == 4 * a + 2
    assert sum(row["winding"] == 1 for row in extras) == 4 * a
    assert sum(row["winding"] == 2 for row in extras) == 2
    mwpm = 2 * d * math.comb(d, m + 1)
    return {"distance":d, "radius":a-1, "structured_faults":len(supports),
            "baseline_coefficient":mwpm, "guarded_coefficient":mwpm+2*d*d*len(extras),
            "baseline_with_a_split_at_this_mark":original, "extra_faults_at_this_mark":extras}


def run(output, config):
    import random
    settings = config["schedules"]
    rng = random.Random(settings["seed"])
    witnesses, trials, cost_witnesses = [], [], []
    for d in settings["distances"]:
        graph, _, decoder = setup(d, 0)
        m = d // 2
        guards = {r: GuardedPairs.build(graph, r) for r in sorted({0, 1, d // 4, (m+1)//2})}
        solve = matching(d)
        witnesses.extend(exact_witnesses(d, graph, decoder, solve, guards))
        trials.extend(randomized(d, graph, decoder, solve, guards, settings, rng))
        cost_witnesses.append(guard_witness(d))
    (output / "schedules.json").write_text(json.dumps(
        {"witnesses":witnesses, "sample_fields":["d","r","cap","physical","commits","winding","optimum_windings"],
         "sampled":trials, "cost_witnesses":cost_witnesses}, separators=(",", ":")) + "\n", encoding="utf-8", newline="\n")
    coefficient = leading(config["leading"]["distance"])
    (output / "leading_structured.json").write_text(json.dumps(coefficient, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(witnesses)} capped replays, {len(trials)} sampled schedules, "
          f"{len(cost_witnesses)} all-syndrome witnesses, {coefficient['structured_faults']} two-arm supports")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--config", type=Path, default=Path("configs/v07_validation.toml"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    run(args.output, tomllib.loads(args.config.read_text(encoding="utf-8")))
