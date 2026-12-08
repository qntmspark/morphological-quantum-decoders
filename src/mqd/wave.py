"""Bounded source-tagged fronts and syndrome-only recovery policies."""

from collections import deque
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from numpy.typing import NDArray

from .codes import Bits, Graph
from .decoders import DecodeResult

EdgeChain = tuple[int, ...]
Adjacency = tuple[tuple[tuple[int, int], ...], ...]


@dataclass(frozen=True)
class Arrival:
    origin: int
    tick: int
    predecessors: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class Decision:
    sources: tuple[int, ...]
    alternatives: tuple[EdgeChain, ...]
    selected: EdgeChain
    reason: str
    margin: float | None = None


class TaggedWave:
    """An offline emulator of finite-speed, independently tagged BFS fronts."""

    def __init__(self, graph: Graph, radius: int = 2, *, cache: bool = True):
        if type(radius) is not int or not 1 <= radius <= 4:
            raise ValueError("radius must be an integer from 1 to 4")
        self.graph, self.radius, self.cache = graph, radius, cache
        neighbors: list[list[tuple[int, int]]] = [[] for _ in range(graph.nodes)]
        self.boundary_neighbors: set[int] = set()
        for edge, (u, v) in enumerate(graph.edges.tolist()):
            if u < 0 or v < 0:
                self.boundary_neighbors.add(max(u, v))
            else:
                neighbors[u].append((v, edge))
                neighbors[v].append((u, edge))
        self.adjacency: Adjacency = tuple(tuple(links) for links in neighbors)
        self._cached: dict[int, dict[int, Arrival]] = {}

    def propagate(self, source: int) -> dict[int, Arrival]:
        if self.cache and source in self._cached:
            return self._cached[source]
        ticks = {source: 0}
        predecessors: dict[int, list[tuple[int, int]]] = {source: []}
        queue = deque([source])
        while queue:
            u = queue.popleft()
            tick = ticks[u] + 1
            if tick > self.radius:
                continue
            for v, edge in self.adjacency[u]:
                if v not in ticks:
                    ticks[v] = tick
                    predecessors[v] = []
                    queue.append(v)
                if ticks[v] == tick:
                    predecessors[v].append((u, edge))
        arrivals = {
            node: Arrival(source, tick, tuple(predecessors[node])) for node, tick in ticks.items()
        }
        if self.cache:
            self._cached[source] = arrivals
        return arrivals

    @staticmethod
    def paths(arrivals: dict[int, Arrival], target: int) -> tuple[EdgeChain, ...]:
        arrival = arrivals[target]
        if arrival.tick == 0:
            return ((),)
        return tuple(
            path + (edge,)
            for parent, edge in arrival.predecessors
            for path in TaggedWave.paths(arrivals, parent)
        )


def trivial_cycle_support(graph: Graph, edges: set[int]) -> bool:
    """Test whether all cycles supported on measured edges have zero logical mask."""
    if not edges:
        return True
    incident: dict[int, list[tuple[int, int]]] = {}
    for edge in edges:
        u, v = map(int, graph.edges[edge])
        if min(u, v) < 0:
            return False
        label = sum(1 << i for i, bit in enumerate(graph.observables[:, edge]) if bit)
        incident.setdefault(u, []).append((v, label))
        incident.setdefault(v, []).append((u, label))
    gauge: dict[int, int] = {}
    for root in incident:
        if root in gauge:
            continue
        queue = [root]
        gauge[root] = 0
        for node in queue:
            for neighbor, label in incident[node]:
                proposed = gauge[node] ^ label
                if neighbor in gauge:
                    if gauge[neighbor] != proposed:
                        return False
                else:
                    gauge[neighbor] = proposed
                    queue.append(neighbor)
    return True


def nearby_components(neighbors: dict[int, tuple[int, ...]]) -> list[tuple[int, ...]]:
    visited: set[int] = set()
    groups = []
    for root in neighbors:
        if root in visited:
            continue
        queue = [root]
        visited.add(root)
        for node in queue:
            for other in neighbors[node]:
                if other not in visited:
                    visited.add(other)
                    queue.append(other)
        groups.append(tuple(sorted(queue)))
    return groups


def _perfect_pairings(
    sources: tuple[int, ...], adjacent: dict[int, tuple[int, ...]], fronts: dict[int, dict[int, Arrival]],
) -> tuple[EdgeChain, ...]:
    if not sources:
        return ((),)
    u, *others = sources
    return tuple(
        path + suffix
        for v in others if v in adjacent[u]
        for path in TaggedWave.paths(fronts[u], v)
        for suffix in _perfect_pairings(tuple(x for x in others if x != v), adjacent, fronts)
    )


class TaggedDecoder:
    """One bounded wave exchange followed by parity-checked tentative commitments."""

    def __init__(
        self, graph: Graph, *, radius: int = 2, policy: str = "certified", buffer: int = 0,
        max_component: int = 4, margin: float = 0.0, cache: bool = True,
        boundary_guard: int = 0,
    ):
        if policy not in ("certified", "greedy"):
            raise ValueError("policy must be certified or greedy")
        if type(buffer) is not int or not 0 <= buffer <= radius:
            raise ValueError("buffer must be an integer within the wave radius")
        if max_component not in (2, 4):
            raise ValueError("max_component must be two or four")
        if not np.isfinite(margin) or margin < 0:
            raise ValueError("margin must be finite and nonnegative")
        if type(boundary_guard) is not int or not 0 <= boundary_guard <= radius:
            raise ValueError("boundary guard must be an integer within the wave radius")
        self.graph = graph
        self.wave = TaggedWave(graph, radius, cache=cache)
        self.policy, self.buffer, self.max_component, self.margin = policy, buffer, max_component, margin
        self._blocked = set(self.wave.boundary_neighbors)
        frontier = self._blocked.copy()
        for _ in range(boundary_guard):
            frontier = {v for u in frontier for v, _ in self.wave.adjacency[u]} - self._blocked
            self._blocked.update(frontier)

    def _choose(
        self, sources: tuple[int, ...], paths: tuple[EdgeChain, ...], field: NDArray | None,
    ) -> Decision:
        distinct = tuple(sorted({tuple(sorted(path)) for path in paths}))
        if not distinct:
            return Decision(sources, (), (), "no perfect pairing")
        if self.policy == "certified" and not trivial_cycle_support(
            self.graph, {edge for path in distinct for edge in path}
        ):
            return Decision(sources, distinct, (), "nontrivial cycle in route union")
        if any(source in self._blocked for source in sources):
            return Decision(sources, distinct, (), "boundary guard")
        if field is None or len(distinct) == 1:
            return Decision(sources, distinct, distinct[0], "accepted")
        def affinity(path: EdgeChain) -> float:
            endpoints = field[self.graph.edges[list(path)]]
            return float((endpoints.mean(axis=1) - np.abs(endpoints[:, 0] - endpoints[:, 1])).sum())
        ranked = sorted(((affinity(path), path) for path in distinct), key=lambda item: (-item[0], item[1]))
        gap = ranked[0][0] - ranked[1][0]
        if gap < self.margin:
            return Decision(sources, distinct, (), "low field margin", gap)
        return Decision(sources, distinct, ranked[0][1], "accepted", gap)

    def decisions(
        self, syndrome: Bits, field: NDArray | None = None,
    ) -> tuple[list[Decision], dict[int, dict[int, Arrival]]]:
        defects = tuple(map(int, np.flatnonzero(syndrome)))
        active = set(defects)
        fronts = {source: self.wave.propagate(source) for source in defects}
        close = {
            u: tuple(sorted(v for v, hit in arrivals.items() if hit.tick == 1 and v in active))
            for u, arrivals in fronts.items()
        }
        if self.policy == "greedy":
            options = sorted(
                (fronts[u][v].tick, u, v)
                for u, v in combinations(defects, 2) if v in fronts[u]
            )
            available = active.copy()
            selected = []
            for _, u, v in options:
                if u in available and v in available:
                    decision = self._choose((u, v), self.wave.paths(fronts[u], v), field)
                    if decision.selected:
                        available.difference_update((u, v))
                    selected.append(decision)
            return selected, fronts

        def isolated(sources: tuple[int, ...]) -> bool:
            return not self.buffer or not any(
                v in active and v not in sources and hit.tick <= self.buffer
                for u in sources for v, hit in fronts[u].items()
            )

        decisions = []
        singletons = set()
        for group, oversized in self._components(close):
            if oversized:
                decisions.append(Decision(group, (), (), "component cap witnessed"))
                continue
            if len(group) == 1:
                singletons.add(group[0])
                continue
            if len(group) % 2 or len(group) > self.max_component:
                decisions.append(Decision(group, (), (), "component parity or cap"))
            elif not isolated(group):
                decisions.append(Decision(group, (), (), "isolation buffer"))
            else:
                choices = _perfect_pairings(group, close, fronts)
                decisions.append(self._choose(group, choices, field))
        nearest = {}
        for u in singletons:
            # Competing sources include defects in adjacent components.
            hits = [(hit.tick, v) for v, hit in fronts[u].items()
                    if v != u and v in active and hit.tick == 2]
            nearest[u] = hits[0][1] if len(hits) == 1 else None
        for u in sorted(singletons):
            v = nearest[u]
            if v is None:
                decisions.append(Decision((u,), (), (), "no unique second-hop partner"))
            elif v > u and nearest.get(v) == u:
                pair = (u, v)
                if isolated(pair):
                    decisions.append(self._choose(pair, self.wave.paths(fronts[u], v), field))
                else:
                    decisions.append(Decision(pair, (), (), "isolation buffer"))
            elif nearest.get(v) != u:
                decisions.append(Decision((u,), (), (), "nonreciprocal partner"))
        return decisions, fronts

    def _components(self, neighbors):
        for group in nearby_components(neighbors):
            yield group, False

    def decode(self, syndromes: Bits, fields: NDArray | None = None) -> DecodeResult:
        if syndromes.ndim != 2 or syndromes.shape[1] != self.graph.nodes:
            raise ValueError("expected a batch with one column per detector")
        if fields is not None and (fields.shape != syndromes.shape or not np.isfinite(fields).all()):
            raise ValueError("expected finite field values on the same detector sites")
        corrections = np.zeros((len(syndromes), len(self.graph.edges)), dtype=bool)
        for row in np.flatnonzero(syndromes.any(axis=1)):
            field = fields[row] if fields is not None else None
            decisions, _ = self.decisions(syndromes[row], field)
            for decision in decisions:
                corrections[row, list(decision.selected)] ^= True
        return DecodeResult(corrections)
