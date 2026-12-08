"""Minimum static observation masks for the outgoing-cost certificate."""

from dataclasses import dataclass
import math
import operator

import numpy as np

from .locality import CompletionMetric


@dataclass(frozen=True)
class ObservationMask:
    """Sites to inspect and require empty, apart from the two measured defects."""

    observed: tuple[int, ...]
    shared_destination: int | None


def minimum_outgoing_mask(
    costs: np.ndarray, budget: float, boundary: tuple[float, float] = (math.inf, math.inf)
) -> ObservationMask | None:
    """Solve the distance-pair conflict graph in quadratic time.

    Each row gives costs from the two endpoints to one other measured site.
    The return value indexes those rows. An optional reusable boundary gives
    the cheapest permitted exit from each endpoint. None means even observing
    every measured destination cannot certify the candidate.
    """
    distances = np.asarray(costs, dtype=float)
    exits = np.asarray(boundary, dtype=float)
    if (distances.ndim != 2 or distances.shape[1] != 2 or exits.shape != (2,)
            or np.any(np.isnan(distances) | (distances < 0))
            or np.any(np.isnan(exits) | (exits < 0))
            or not math.isfinite(budget) or budget < 0):
        raise ValueError("expected nonnegative costs and a finite nonnegative budget")
    if exits.sum() <= budget:
        return None
    left, right = distances.T
    possible = (left + exits[1] > budget) & (right + exits[0] > budget)
    best = np.zeros(len(left), dtype=bool)
    shared = None
    best_count = 0
    # Every nonempty ordinary independent set has an attained left minimum.
    for alpha in np.unique(left[possible]):
        unobserved = possible & (left >= alpha) & (alpha + right > budget)
        count = int(unobserved.sum())
        if count > best_count:
            best, best_count, shared = unobserved, count, None
    # A conflicting pair of minima can be harmless when both name one site.
    for p in np.flatnonzero(possible & (left + right <= budget)):
        unobserved = possible & (left + right[p] > budget) & (left[p] + right > budget)
        unobserved[p] = True
        count = int(unobserved.sum())
        if count > best_count:
            best, best_count, shared = unobserved, count, int(p)
    return ObservationMask(tuple(map(int, np.flatnonzero(~best))), shared)


def optimize_observations(metric: CompletionMetric, edge: int, budget: float) -> ObservationMask | None:
    """Include the candidate endpoints in an optimal relative-graph mask."""
    edge = operator.index(edge)
    if not 0 <= edge < len(metric.cost):
        raise ValueError("edge index is out of range")
    u, v = map(int, metric.graph.edges[edge])
    if min(u, v) < 0 or u == v or metric.cost[edge] != metric.distance[u, v]:
        raise ValueError("candidate must be a shortest path between distinct measured endpoints")
    other = np.flatnonzero(~np.isin(np.arange(metric.graph.nodes), (u, v)))
    bounds = metric.distance[[u, v]][:, other].T
    result = minimum_outgoing_mask(bounds, budget, tuple(metric.boundary_distance[[u, v]]))
    if result is None:
        return None
    observed = tuple(sorted((u, v, *map(int, other[list(result.observed)]))))
    shared = int(other[result.shared_destination]) if result.shared_destination is not None else None
    return ObservationMask(observed, shared)


def toric_masks(distance: int, budget: int) -> dict[str, tuple[int, ...]]:
    """Masks in row-major order for the pair (0, 0), (1, 0) on an odd torus.

    The balanced optimized mask is sharp in the outgoing-cost family for
    1 <= budget < distance and for the all-syndrome exchange budget
    budget == distance. At budget zero both endpoints must still be observed.
    """
    distance, budget = operator.index(distance), operator.index(budget)
    if distance < 3 or not distance % 2 or not 0 <= budget <= distance:
        raise ValueError("need odd distance >= 3 and a budget from zero through distance")

    def circular(value):
        wrapped = value % distance
        return min(wrapped, distance - wrapped)

    radii = (budget // 2, (budget - 1) // 2)
    one_ball_radius = (budget + 1) // 2 if budget > 1 else 0
    masks = {name: [0, 1] for name in ("symmetric", "asymmetric", "optimized")}
    for site in range(2, distance * distance):
        row, column = divmod(site, distance)
        left = circular(column) + circular(row)
        right = circular(column - 1) + circular(row)
        if min(left, right) <= radii[0]:
            masks["symmetric"].append(site)
        if right <= radii[0] or left <= radii[1]:
            masks["optimized"].append(site)
        if right <= one_ball_radius:
            masks["asymmetric"].append(site)
    return {name: tuple(sites) for name, sites in masks.items()}
