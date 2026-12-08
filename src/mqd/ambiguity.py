"""GF(2) observation spaces and exact syndrome/signature probability tables."""

from dataclasses import dataclass

import numpy as np

from .codes import Bits, Graph
from .correlated import ParityNoise


def bit_labels(bits: Bits) -> np.ndarray:
    """Encode boolean coordinates in little-endian order."""
    if bits.shape[-1] > 62:
        raise ValueError("integer labels require at most 62 coordinates")
    return np.asarray(bits, dtype=np.int64) @ (1 << np.arange(bits.shape[-1], dtype=np.int64))


def incidence(graph: Graph) -> Bits:
    result = np.zeros((graph.nodes,len(graph.edges)),dtype=bool)
    for endpoints in graph.edges.T:
        measured = np.flatnonzero(endpoints >= 0)
        result[endpoints[measured],measured] ^= True
    return result


def binary_rank(matrix: Bits) -> int:
    reduced = np.array(matrix, dtype=bool, copy=True)
    rank = 0
    for column in range(reduced.shape[1]):
        rows = np.flatnonzero(reduced[rank:, column])
        if len(rows):
            pivot = rank + rows[0]
            reduced[[rank, pivot]] = reduced[[pivot, rank]]
            other = np.flatnonzero(reduced[rank+1:, column]) + rank + 1
            reduced[other] ^= reduced[rank]
            rank += 1
            if rank == len(reduced):
                break
    return rank


@dataclass(frozen=True)
class Ambiguity:
    observation_rank: int
    solution_dimension: int
    signature_dimension: int


def affine_ambiguity(observation: Bits, logical: Bits) -> Ambiguity:
    """Dimensions for any nonempty fiber of an unrestricted linear observation."""
    rank = binary_rank(observation)
    joint_rank = binary_rank(np.vstack((observation, logical)))
    return Ambiguity(rank, observation.shape[1]-rank, joint_rank-rank)


@dataclass(frozen=True)
class CommitmentRisk:
    mass: float
    defer_failure: float
    commit_failure: float
    harmful: float
    beneficial: float

    @property
    def excess(self) -> float:
        return self.harmful - self.beneficial


@dataclass(frozen=True)
class HomologyPosterior:
    """Joint law of the selected syndrome coordinates and raw logical cut bits."""

    sites: tuple[int, ...]
    joint: np.ndarray

    @classmethod
    def build(cls, graph: Graph, noise: ParityNoise, sites=None, *, max_bits: int = 20):
        sites = tuple(range(graph.nodes)) if sites is None else tuple(sites)
        if len(set(sites)) != len(sites) or any(v < 0 or v >= graph.nodes for v in sites):
            raise ValueError("need distinct valid detector indices")
        if len(noise.independent) != len(graph.edges):
            raise ValueError("noise and graph must have the same physical edge count")
        count = len(sites) + len(graph.observables)
        if not 0 <= max_bits <= 24 or count > max_bits:
            raise ValueError("exact posterior exceeds its projected bit budget")
        columns = np.vstack((incidence(graph)[list(sites)], graph.observables))
        edge_labels = bit_labels(columns.T)
        states = np.arange(1 << count, dtype=np.int64)
        mass = np.zeros(len(states))
        mass[0] = 1.
        for mechanism in noise.generators:
            p = mechanism.probability
            edges = list(mechanism.edges)
            if not 0 <= p <= 1 or any(e < 0 or e >= len(edge_labels) for e in edges):
                raise ValueError("invalid latent probability or edge")
            signature = int(np.bitwise_xor.reduce(edge_labels[edges], initial=0))
            if signature:
                mass = (1-p)*mass + p*mass[states ^ signature]
        classes = 1 << len(graph.observables)
        joint = mass.reshape(classes, 1 << len(sites)).T
        joint.setflags(write=False)
        return cls(sites, joint)

    def distribution(self, observations: Bits) -> np.ndarray:
        """Conditional cut probabilities; incompatible observations have NaN rows."""
        if observations.shape[-1] != len(self.sites):
            raise ValueError("observation length does not match query")
        row = self.joint[bit_labels(observations)]
        total = row.sum(axis=-1, keepdims=True)
        return np.divide(row, total, out=np.full_like(row, np.nan), where=total > 0)

    def commitment_risk(
        self, graph: Graph, fallback: np.ndarray, correction: Bits,
        observation_mask: Bits, observation_value: Bits,
    ) -> CommitmentRisk:
        """Compare committing and deferring, marginalizing the full-syndrome fallback."""
        if self.sites != tuple(range(graph.nodes)) or fallback.shape != (len(self.joint),):
            raise ValueError("exact fallback risk requires the full syndrome table")
        if observation_mask.shape != (graph.nodes,) or observation_value.shape != observation_mask.shape:
            raise ValueError("invalid conditioning vectors")
        mask = int(bit_labels(observation_mask))
        observed = int(bit_labels(observation_value)) & mask
        states = np.flatnonzero(self.joint.sum(axis=1) > 0)
        selected = states[(states & mask) == observed]
        probabilities = self.joint[selected]
        total = float(probabilities.sum())
        if not total:
            raise ValueError("conditioning event has zero probability")
        corrected_syndrome = selected ^ bit_labels(graph.syndrome(correction))
        deferred = fallback[selected]
        shifted = fallback[corrected_syndrome]
        if not np.all((0 <= deferred) & (deferred < self.joint.shape[1])) or not np.all(
            (0 <= shifted) & (shifted < self.joint.shape[1])
        ):
            raise ValueError("fallback is missing a selected or shifted syndrome")
        final = shifted ^ bit_labels(graph.observable_parities(correction))
        index = np.arange(len(selected))
        defer_success = probabilities[index, deferred]
        commit_success = probabilities[index, final]
        changed = deferred != final
        return CommitmentRisk(total, 1-float(defer_success.sum())/total,
            1-float(commit_success.sum())/total, float(defer_success[changed].sum())/total,
            float(commit_success[changed].sum())/total)
