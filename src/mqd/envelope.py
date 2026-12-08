"""Bounded recovery envelopes with an explicit relative cycle certificate."""

from dataclasses import dataclass

import numpy as np

from .codes import Bits, Graph
from .decoders import MatchingDecoder
from .wave import trivial_cycle_support


@dataclass(frozen=True)
class EnvelopeResult:
    correction: Bits
    support: tuple[int, ...]
    radius: int
    reason: str


def relative_support_certificate(graph: Graph, support: set[int]) -> bool:
    """Contract unmeasured boundary vertices, then test every resulting cycle."""
    if (graph.edges < 0).any():
        contracted = Graph(graph.nodes+1,np.where(graph.edges < 0,graph.nodes,graph.edges),graph.observables)
        return trivial_cycle_support(contracted,support)
    return trivial_cycle_support(graph,support)


def adaptive_envelope(
    graph: Graph, syndrome: Bits, group: tuple[int, ...], probabilities: np.ndarray, *,
    max_radius: int, min_radius: int = 0, buffer: int = 0,
) -> EnvelopeResult:
    """Try nested supports for one observed group, abstaining on cycle or buffer failure.

    This tests a recovery region. An error-support or distance condition is
    separately necessary for a logical guarantee.
    """
    if not group or not 0 <= min_radius <= max_radius or buffer < 0:
        raise ValueError("invalid envelope search")
    if not all(0 <= site < graph.nodes and syndrome[site] for site in group):
        raise ValueError("the proposed group must comprise measured defects")
    neighbors = [[] for _ in range(graph.nodes)]
    for a,b in graph.edges:
        if min(a,b) >= 0:
            neighbors[a].append(b)
            neighbors[b].append(a)
    claimed = set(group)
    outside = set(np.flatnonzero(syndrome)) - claimed
    seen,frontier = claimed.copy(),claimed.copy()
    zero = np.zeros(len(graph.edges),dtype=bool)
    reason = "no supported chain"
    for radius in range(max_radius+1):
        if radius >= min_radius:
            guard = seen.copy()
            for _ in range(buffer):
                guard.update(v for u in tuple(guard) for v in neighbors[u])
            if outside & guard:
                return EnvelopeResult(zero,(),radius,"outside defect in buffer")
            support = tuple(i for i,(a,b) in enumerate(graph.edges)
                            if (a in seen or a < 0) and (b in seen or b < 0))
            if support and relative_support_certificate(graph,set(support)):
                local_edges = graph.edges[list(support)]
                global_nodes = np.unique(local_edges[local_edges >= 0])
                if claimed <= set(global_nodes):
                    compact = {int(value):i for i,value in enumerate(global_nodes)}
                    edges = np.array([[compact.get(int(v),-1) for v in edge] for edge in local_edges])
                    local = Graph(len(global_nodes),edges,graph.observables[:,support].copy())
                    solver = MatchingDecoder(local,probabilities[list(support)])
                    requested = np.isin(global_nodes,group)[None,:]
                    try:
                        part = solver.decode(requested).corrections[0]
                    except ValueError:
                        part = None
                    if part is not None and np.array_equal(local.syndrome(part),requested[0]):
                        correction = zero.copy()
                        correction[list(support)] = part
                        return EnvelopeResult(correction,support,radius,"accepted")
            elif support:
                return EnvelopeResult(zero,support,radius,"nontrivial relative cycle")
        next_nodes = {v for u in frontier for v in neighbors[u]} - seen
        seen.update(next_nodes)
        frontier = next_nodes
    return EnvelopeResult(zero,(),max_radius,reason)
