"""Matching, bounded toric stencil rules and residual-matching hybrids."""

from dataclasses import dataclass
from math import log, log1p
from typing import Protocol

import numpy as np
import pymatching

from .codes import Bits, Graph, Ints


@dataclass(frozen=True)
class DecodeResult:
    corrections: Bits
    fallback: Bits | None = None


class Decoder(Protocol):
    def decode(self, syndromes: Bits) -> DecodeResult: ...


class MatchingDecoder:
    def __init__(self, graph: Graph, probabilities: np.ndarray):
        if probabilities.shape != (len(graph.edges),) or not np.all(
            (probabilities >= 0) & (probabilities < 0.5)
        ):
            raise ValueError("matching needs one edge probability in [0, 0.5) per edge")
        weights = {
            float(p): log1p(-p) - log(p)
            for p in np.unique(probabilities) if p > 0
        }
        # More costly than any correction using only nonzero-probability edges.
        impossible_weight = len(graph.edges) * max(weights.values(), default=1.0) + 1
        self._matching = pymatching.Matching()
        for edge, ((u, v), p) in enumerate(zip(graph.edges, probabilities, strict=True)):
            weight = weights.get(float(p), impossible_weight)
            if u == -1 or v == -1:
                self._matching.add_boundary_edge(int(max(u, v)), fault_ids=edge, weight=weight)
            else:
                self._matching.add_edge(int(u), int(v), fault_ids=edge, weight=weight)
        if self._matching.num_edges != len(graph.edges):
            raise ValueError("matching could not represent every edge and its weight")

    def decode(self, syndromes: Bits) -> DecodeResult:
        correction = self._matching.decode_batch(syndromes.astype(np.uint8, copy=False))
        return DecodeResult(correction.astype(bool, copy=False))


@dataclass(frozen=True)
class DiffusionRule:
    cycles: int = 3
    steps: int = 4
    diffusion: float = 0.8
    retention: float = 0.85
    margin: float = 1e-12

    def __post_init__(self) -> None:
        if any(type(n) is not int or n < 1 for n in (self.steps, self.cycles)):
            raise ValueError("diffusion needs positive integer cycles and steps")
        if not (0 <= self.diffusion <= 1 and 0 <= self.retention <= 1):
            raise ValueError("diffusion and retention must be in [0, 1]")
        if not np.isfinite(self.margin) or self.margin < 0:
            raise ValueError("margin must be finite and nonnegative")


class LocalToricDecoder:
    """Fixed-depth toric adjacent annihilation, optionally with diffusive hops."""

    def __init__(self, distance: int, order: Ints, rule: DiffusionRule | None = None):
        grid = np.arange(distance * distance).reshape(distance, distance)
        n = grid.size
        # Directions are east, west, south, north and also define hop arbitration priority.
        self._neighbors = tuple(
            np.roll(grid, shift, axis=axis).ravel()
            for axis, shift in ((1, -1), (1, 1), (0, -1), (0, 1))
        )
        east, west, south, north = self._neighbors
        self._edges = (order[:n], order[west], order[n:], order[n + north])
        self._qubits = len(order)
        self._rule = rule
        cols = np.indices(grid.shape)[1]
        rows = cols.T
        along_line = np.arange(distance) % 2
        if distance % 2:
            along_line[-1] = 2
        self._layers = []
        for coord, neighbor, edge_ids in (
            (cols, east, self._edges[0]), (rows, south, self._edges[2]),
        ):
            for color in range(int(along_line.max()) + 1):
                sources = np.flatnonzero(along_line[coord.ravel()] == color)
                self._layers.append((sources, neighbor[sources], edge_ids[sources]))

    @property
    def stencil_pass_bound(self) -> int:
        colors = len(self._layers)
        if self._rule is None:
            return colors
        return colors + self._rule.cycles * (colors + self._rule.steps + 1 + 4)

    def _annihilate(self, occupancy: Bits, corrections: Bits) -> None:
        for source, target, edges in self._layers:
            active = occupancy[:, source] & occupancy[:, target]
            occupancy[:, source] ^= active
            occupancy[:, target] ^= active
            corrections[:, edges] ^= active

    def _diffuse(self, occupancy: Bits, rule: DiffusionRule) -> np.ndarray:
        # Solve a fixed number of source-driven, damped diffusion steps.
        source = occupancy.astype(float)
        field = np.zeros_like(source)
        for _ in range(rule.steps):
            neighbors = [field[:, indices] for indices in self._neighbors]
            # Sum opposite pairs before combining axes to reduce directional roundoff.
            average = ((neighbors[0] + neighbors[1]) + (neighbors[2] + neighbors[3])) * 0.25
            field = source + rule.retention * ((1 - rule.diffusion) * field + rule.diffusion * average)
        return field

    def _follow_field(self, occupancy: Bits, corrections: Bits, field: np.ndarray, margin: float) -> None:
        choices = np.stack([
            np.where(occupancy[:, indices], -np.inf, field[:, indices])
            for indices in self._neighbors
        ], axis=0)
        winner = choices.argmax(axis=0)
        best = choices.max(axis=0)
        second = np.partition(choices, -2, axis=0)[-2]
        # Ties stay put. Since field values are nonnegative, an all-blocked site cannot win.
        preferred = np.where(occupancy & (best > second + margin), winner, -1)
        for direction, (targets, edges) in enumerate(zip(self._neighbors, self._edges, strict=True)):
            move = (preferred == direction) & ~occupancy[:, targets]
            occupancy ^= move
            occupancy[:, targets] ^= move
            corrections[:, edges] ^= move

    def _hop(self, occupancy: Bits, corrections: Bits, rule: DiffusionRule) -> None:
        self._follow_field(occupancy, corrections, self._diffuse(occupancy, rule), rule.margin)

    def decode(self, syndromes: Bits) -> DecodeResult:
        occupancy = syndromes.copy()
        corrections = np.zeros((len(syndromes), self._qubits), dtype=bool)
        self._annihilate(occupancy, corrections)
        if self._rule is not None:
            for _ in range(self._rule.cycles):
                self._hop(occupancy, corrections, self._rule)
                self._annihilate(occupancy, corrections)
        return DecodeResult(corrections)


@dataclass
class ResidualMatching:
    graph: Graph
    local: Decoder
    matching: MatchingDecoder

    def decode(self, syndromes: Bits) -> DecodeResult:
        correction = self.local.decode(syndromes).corrections
        residual = syndromes ^ self.graph.syndrome(correction)
        fallback = residual.any(axis=1)
        if fallback.any():
            correction[fallback] ^= self.matching.decode(residual[fallback]).corrections
        return DecodeResult(correction, fallback)
