"""Graphlike parity-noise generators with prescribed per-qubit marginals."""

from collections import defaultdict
from dataclasses import dataclass
from math import log, log1p

import numpy as np
import pymatching

from .codes import Bits, CSSCode, Graph


@dataclass(frozen=True)
class Generator:
    edges: tuple[int, ...]
    probability: float


@dataclass(frozen=True)
class ParityNoise:
    independent: np.ndarray
    shared: tuple[Generator, ...]

    @property
    def generators(self) -> tuple[Generator, ...]:
        return tuple(Generator((i,), float(p)) for i, p in enumerate(self.independent) if p) + self.shared

    def exact_marginals(self) -> np.ndarray:
        product = 1 - 2 * self.independent.copy()
        for generator in self.shared:
            product[list(generator.edges)] *= 1 - 2 * generator.probability
        return (1 - product) / 2

    def sample(self, rng: np.random.Generator, shots: int) -> Bits:
        errors = rng.random((shots, len(self.independent))) < self.independent
        latent = rng.random((shots, len(self.shared)))
        for j, generator in enumerate(self.shared):
            errors[:, list(generator.edges)] ^= (latent[:, j] < generator.probability)[:, None]
        return errors


def controlled_strings(
    code: CSSCode, marginal: float | np.ndarray, *, length: int = 1, share: float = 0.55,
    axes: tuple[int, ...] = (0, 1),
) -> ParityNoise:
    """Use XOR of independent latent strings, then fill missing marginal mass.

    Axis 0 is the horizontal edge set and axis 1 is the vertical edge set.
    """
    d = code.distance
    if code.geometry != "toric" or not 1 <= length < d / 2:
        raise ValueError("use a periodic toric code and straight strings shorter than d/2")
    if not 0 <= share <= 1 or not set(axes) <= {0, 1} or len(set(axes)) != len(axes):
        raise ValueError("invalid string share or axes")
    target = np.broadcast_to(np.asarray(marginal, dtype=float), (code.qubits,)).copy()
    if not np.all((target >= 0) & (target < .5)):
        raise ValueError("marginals must be in [0, 0.5)")
    if length == 1 or not share:
        return ParityNoise(target, ())
    product = np.ones(code.qubits)
    shared = []
    for axis in axes:
        for row in range(d):
            for col in range(d):
                edges = tuple(
                    axis*d*d + (row + (step if axis else 0)) % d * d
                    + (col + (step if not axis else 0)) % d
                    for step in range(length)
                )
                probability = share * float(target[list(edges)].min()) / length
                if probability:
                    shared.append(Generator(edges, probability))
                    product[list(edges)] *= 1 - 2 * probability
    q = (1 - product) / 2
    if np.any(q - target > 1e-12):
        raise ValueError("shared mechanisms exceed the requested marginal")
    independent = np.maximum(0., (target - q) / product)
    return ParityNoise(independent, tuple(shared))


def hotspot_marginals(d: int, average: float, phase: int, spread: float = 1.6) -> np.ndarray:
    """Traveling periodic hotspot with spatially normalized mean."""
    row, col = np.indices((d, d))
    dx = (col - phase + d // 2) % d - d // 2
    dy = (row - d // 2 + d // 2) % d - d // 2
    bump = .45 + np.exp(-(dx*dx+dy*dy) / (2*spread*spread))
    return np.tile((average * bump / bump.mean()).ravel(), 2)


def sticky_readout(
    rng: np.random.Generator, shots: int, rounds: int, checks: int, q: float, persistence: float,
) -> Bits:
    """Stationary phenomenological readout flips with lag-one correlation persistence."""
    if not 0 <= q < .5 or not 0 <= persistence < 1 or rounds < 1:
        raise ValueError("invalid readout noise parameters")
    bits = rng.random((rounds, shots, checks)) < q
    retain = rng.random((rounds-1, shots, checks)) < persistence
    for t in range(1, rounds):
        bits[t] = np.where(retain[t-1], bits[t-1], bits[t])
    return bits


def leakage_proxy_readout(
    rng: np.random.Generator, shots: int, rounds: int, d: int, q: float,
) -> Bits:
    """Toy paired readout bursts with long dwell; no leakage-level physics."""
    rate = .27*q
    shared = sticky_readout(rng,shots,rounds,d*d,rate,.86).reshape(rounds,shots,d,d)
    parity = shared ^ np.roll(shared,1,axis=-1)
    contribution = 2*rate*(1-rate)
    background = (q-contribution)/(1-2*contribution)
    return parity.reshape(rounds,shots,-1) ^ (rng.random((rounds,shots,d*d))<background)


def _syndrome_and_cuts(graph: Graph, generator: Generator) -> tuple[tuple[int, ...], tuple[int, ...]]:
    toggled: set[int] = set()
    for edge in generator.edges:
        for node in graph.edges[edge]:
            if node >= 0:
                toggled.symmetric_difference_update({int(node)})
    cuts = tuple(np.flatnonzero(np.logical_xor.reduce(graph.observables[:, generator.edges], axis=1)))
    return tuple(sorted(toggled)), cuts


class GeneratorMatching:
    """Strong known-noise reference for independent graphlike latent mechanisms."""

    def __init__(self, graph: Graph, model: ParityNoise):
        measures: dict[tuple[int, ...], dict[tuple[int, ...], float]] = defaultdict(dict)
        for generator in model.generators:
            sites, logicals = _syndrome_and_cuts(graph, generator)
            if len(sites) not in (1, 2):
                raise ValueError("a latent mechanism is not graphlike")
            existing = measures[sites].get(logicals, 0.)
            measures[sites][logicals] = existing + generator.probability - 2*existing*generator.probability
        solver = pymatching.Matching()
        self._logical_by_edge = {}
        for sites, mechanisms in measures.items():
            if len(mechanisms) != 1:
                raise ValueError("parallel mechanisms carry different logical masks")
            logicals, probability = next(iter(mechanisms.items()))
            weight = log1p(-probability) - log(probability)
            label = sites if len(sites) == 2 else (-1, sites[0])
            self._logical_by_edge[label] = list(map(int, logicals))
            if len(sites) == 1:
                solver.add_boundary_edge(sites[0], fault_ids=set(map(int, logicals)), weight=weight)
            else:
                solver.add_edge(*sites, fault_ids=set(map(int, logicals)), weight=weight)
        if solver.num_detectors != graph.nodes or solver.num_fault_ids != graph.observables.shape[0]:
            raise ValueError("matching reference does not cover all nodes and observables")
        self.solver = solver

    def predict(self, syndromes: Bits) -> Bits:
        return self.solver.decode_batch(syndromes).astype(bool)

    def verify(self, syndromes: Bits, predictions: Bits) -> None:
        for source,predicted in zip(syndromes,predictions,strict=True):
            endpoints: set[int] = set()
            logical = np.zeros_like(predicted)
            for left,right in self.solver.decode_to_edges_array(source):
                a,b = sorted((int(left),int(right)))
                endpoints.symmetric_difference_update((a,b))
                logical[self._logical_by_edge[a,b]] ^= True
            endpoints.discard(-1)
            if endpoints != set(np.flatnonzero(source)) or np.any(logical ^ predicted):
                raise RuntimeError("latent path did not reproduce the syndrome and logical prediction")
