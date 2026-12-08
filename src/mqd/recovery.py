"""Separate syndrome field dynamics from edge moves and soft matching costs."""

from dataclasses import dataclass

import numpy as np

from .codes import Bits, Graph, Ints
from .decoders import DecodeResult, DiffusionRule, LocalToricDecoder, MatchingDecoder
from .dynamics import SyndromeField


class FieldToricDecoder(LocalToricDecoder):
    """Reachable-neighbor recovery with a pluggable scalar potential."""

    def __init__(self, distance: int, order: Ints, model: SyndromeField, rule: DiffusionRule):
        if getattr(model, "steps", None) != rule.steps:
            raise ValueError("model and update schedule must have the same stencil depth")
        super().__init__(distance, order, rule)
        self.distance = distance
        self.model = model

    def _diffuse(self, occupancy: Bits, rule: DiffusionRule) -> np.ndarray:
        shape = occupancy.shape
        source = occupancy.reshape(-1, self.distance, self.distance)
        return self.model.potential(source.astype(float)).reshape(shape)


@dataclass(frozen=True)
class Frame:
    step: str
    syndrome: Bits
    correction: Bits
    field: np.ndarray | None = None


def trace_local(decoder: LocalToricDecoder, syndrome: Bits) -> list[Frame]:
    """A diagnostic replay of one shot. Only its syndrome is passed to the decoder."""
    occupancy = syndrome[np.newaxis, :].copy()
    corrections = np.zeros((1, decoder._qubits), dtype=bool)
    frames = [Frame("input", occupancy[0].copy(), corrections[0].copy())]

    def snapshot(step: str, field: np.ndarray | None = None) -> None:
        values = field[0].copy() if field is not None else None
        frames.append(Frame(step, occupancy[0].copy(), corrections[0].copy(), values))

    decoder._annihilate(occupancy, corrections)
    snapshot("adjacent")
    if decoder._rule is not None:
        for _ in range(decoder._rule.cycles):
            field = decoder._diffuse(occupancy, decoder._rule)
            snapshot("field", field)
            decoder._follow_field(occupancy, corrections, field, decoder._rule.margin)
            snapshot("hop")
            decoder._annihilate(occupancy, corrections)
            snapshot("adjacent")
    return frames


class SoftFieldMatching:
    """Globally assisted experimental decoder. Costs are a proxy for beliefs."""

    def __init__(self, graph: Graph, distance: int, p: float, model: SyndromeField, strength: float):
        if not 0 <= strength < 1:
            raise ValueError("strength must be in [0, 1)")
        if graph.nodes != distance**2 or (graph.edges < 0).any():
            raise ValueError("soft matching currently requires a single toric grid")
        self.graph = graph
        self.distance = distance
        self.p = p
        self.model = model
        self.strength = strength
        self.base = MatchingDecoder(graph, np.full(len(graph.edges), p))

    def decode(self, syndromes: Bits) -> DecodeResult:
        if not self.strength or not self.p:
            return self.base.decode(syndromes)
        results = np.zeros((len(syndromes), len(self.graph.edges)), dtype=bool)
        active = syndromes.any(axis=1)
        if not active.any():
            return DecodeResult(results)
        source = syndromes[active].reshape(-1, self.distance, self.distance).astype(float)
        fields = self.model.potential(source).reshape(-1, self.graph.nodes)
        # Discount edges with high endpoint mean. The graph solve is still global.
        salience = fields[:, self.graph.edges].mean(axis=-1)
        peak = salience.max(axis=1, keepdims=True)
        score = np.divide(salience, peak, out=np.zeros_like(salience), where=peak > 0)
        base_cost = np.log1p(-self.p) - np.log(self.p)
        adjusted_odds = np.exp(-base_cost * (1 - self.strength * score))
        effective_p = adjusted_odds / (1 + adjusted_odds)
        for row, weights in zip(np.flatnonzero(active), effective_p, strict=True):
            solver = MatchingDecoder(self.graph, weights)
            results[row] = solver.decode(syndromes[row:row+1]).corrections[0]
        return DecodeResult(results)
