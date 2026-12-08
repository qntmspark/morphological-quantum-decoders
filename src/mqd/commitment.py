"""Irreversible local choices and exchange-certified pairing."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse.csgraph import shortest_path

from .codes import Bits, Graph, toric_code
from .decoders import MatchingDecoder
from .envelope import relative_support_certificate


def detector_distances(graph: Graph, costs: np.ndarray) -> np.ndarray:
    """Distances on a closed measured graph, preserving the cheapest parallel edge."""
    if costs.shape != (len(graph.edges),) or not np.all(np.isfinite(costs) & (costs > 0)):
        raise ValueError("need one finite positive cost per edge")
    if (graph.edges < 0).any():
        raise ValueError("exchange tests require a closed measured graph")
    matrix = np.full((graph.nodes,graph.nodes), np.inf)
    a,b = graph.edges.T
    np.minimum.at(matrix,(a,b),costs)
    np.minimum.at(matrix,(b,a),costs)
    np.fill_diagonal(matrix,0)
    return shortest_path(matrix,directed=False)


def exchange_margin(distance: np.ndarray, u: int, v: int, exterior: np.ndarray) -> float:
    """Worst change in a two-pair exchange with potential exterior endpoints."""
    x,y = np.triu_indices(len(exterior),1)
    if len(x) == 0:
        return float("inf")
    a,b = exterior[x],exterior[y]
    crossed = np.minimum(distance[u,a]+distance[v,b],distance[u,b]+distance[v,a])
    return float(np.min(crossed - distance[u,v] - distance[a,b]))


@dataclass(frozen=True)
class ExchangeGuard:
    radius: int
    endpoints: np.ndarray
    neighborhood: Bits
    margins: np.ndarray
    unique_support_class: Bits
    shortest: Bits

    @classmethod
    def build(cls, graph: Graph, costs: np.ndarray, radius: int, distance: np.ndarray | None = None):
        if not isinstance(radius,int) or radius < 0:
            raise ValueError("guard radius must be a nonnegative integer")
        if (graph.edges < 0).any():
            raise ValueError("guard construction requires a closed graph")
        distance = detector_distances(graph,costs) if distance is None else distance
        hops = detector_distances(graph,np.ones(len(graph.edges)))
        a,b = graph.edges.T
        neighborhood = np.minimum(hops[a],hops[b]) <= radius
        margins = np.array([exchange_margin(distance,u,v,np.flatnonzero(~near))
                            for (u,v),near in zip(graph.edges,neighborhood,strict=True)])
        classes = []
        for u,v in graph.edges:
            along = np.minimum(distance[u,a]+distance[b,v],distance[u,b]+distance[a,v]) + costs
            possible = set(np.flatnonzero(np.isclose(along,distance[u,v],atol=1e-12,rtol=1e-12)))
            classes.append(relative_support_certificate(graph,possible))
        return cls(radius,graph.edges,neighborhood,margins,np.array(classes),costs == distance[a,b])

    def accepts(self, source: Bits, edge: np.ndarray, *, strict: bool = False) -> Bits:
        """Certify isolated pairings using only guard observations at runtime."""
        masks = self.neighborhood[edge]
        endpoints = self.endpoints[edge]
        active_pair = source[np.arange(len(source))[:,None],endpoints].all(axis=1)
        empty_guard = active_pair & ((source & masks).sum(axis=1) == 2)
        margin = self.margins[edge]
        exchange = margin > 0 if strict else margin >= 0
        return empty_guard & exchange & self.unique_support_class[edge] & self.shortest[edge]


def compatible_supports(graph: Graph, supports: list[set[int]]) -> bool:
    """Logical uniqueness on the union of candidate supports."""
    return relative_support_certificate(graph,set().union(*supports))


def constrained_matching(graph: Graph, syndrome: Bits, edge: int, include: bool) -> Bits:
    """Uniform minimum-weight chain with one frozen physical edge decision."""
    possible = np.ones(len(graph.edges),dtype=bool)
    possible[edge] = False
    result = ~possible if include else np.zeros_like(possible)
    remaining = syndrome ^ graph.syndrome(result)
    residual = Graph(graph.nodes,graph.edges[possible],graph.observables[:,possible])
    decoder = MatchingDecoder(residual,np.full(int(possible.sum()),.05))
    result[possible] = decoder.decode(remaining[None,:]).corrections[0]
    if not np.array_equal(graph.syndrome(result),syndrome):
        raise RuntimeError("frozen-edge completion did not close the syndrome")
    return result


def toric_witness(distance: int, radius: int) -> dict:
    """Two distance-(r+1) row faults with indistinguishable radius-r observations."""
    if radius < 0 or distance < 2*radius+3:
        raise ValueError("need d >= 2r+3")
    graph = toric_code(distance).x
    radius_mask = detector_distances(graph,np.ones(len(graph.edges)))[0] <= radius
    rows = []
    for support in (range(radius+1),range(distance-radius-1,distance)):
        error = np.isin(np.arange(len(graph.edges)),support)
        source = graph.syndrome(error)
        wrong = constrained_matching(graph,source,0,not error[0])
        good = constrained_matching(graph,source,0,error[0])
        rows.append({"fault":np.flatnonzero(error).tolist(),"syndrome":np.flatnonzero(source).tolist(),
                     "observed":np.flatnonzero(source & radius_mask).tolist(),"best_uses_mark":bool(error[0]),
                     "correct_cost":int(good.sum()),"opposite_cost":int(wrong.sum()),
                     "forced":np.flatnonzero(wrong).tolist(),
                     "forced_logicals":graph.observable_parities(error^wrong).astype(int).tolist()})
    return {"distance":distance,"radius":radius,"marked_edge":0,"visible":np.flatnonzero(radius_mask).tolist(),
            "cases":rows}


def guard_witness(distance: int) -> dict:
    """Tight empty-guard counterexample for committing an adjacent toric pair."""
    if distance < 3 or distance % 2 == 0:
        raise ValueError("need an odd toric distance of at least three")
    graph = toric_code(distance).x
    half = distance//2
    # The other endpoints are (0, m) and (m+1, 0) in (x,y) coordinates.
    across = list(range(1,half+1))
    down = [distance*distance+y*distance for y in range(half)]
    fault = np.isin(np.arange(len(graph.edges)),across+down)
    simple = np.arange(len(graph.edges)) == 0
    source = graph.syndrome(fault)
    matcher = MatchingDecoder(graph,np.full(len(graph.edges),.055))
    direct = matcher.decode(source[None,:]).corrections[0]
    forced = matcher.decode((source^graph.syndrome(simple))[None,:]).corrections[0]^simple
    metric = detector_distances(graph,np.ones(len(graph.edges)))
    local = np.minimum(metric[0],metric[1]) <= half-1
    assert np.array_equal(source & local,graph.syndrome(simple) & local)
    assert np.array_equal(graph.syndrome(forced),source)
    return {"distance":distance,"radius":half-1,"fault_weight":int(fault.sum()),
            "defects":np.flatnonzero(source).tolist(),"visible_defects":np.flatnonzero(source & local).tolist(),
            "visible":np.flatnonzero(local).tolist(),
            "fault":np.flatnonzero(fault).tolist(),"direct":np.flatnonzero(direct).tolist(),
            "forced":np.flatnonzero(forced).tolist(),"direct_cost":int(direct.sum()),"forced_cost":int(forced.sum()),
            "winding":graph.observable_parities(fault^forced).astype(int).tolist()}


def logical_counterfactual(truth: Bits, direct: Bits, committed: Bits) -> np.ndarray:
    """Class 0 is unchanged success/failure, 1 harmful, and 2 beneficial."""
    deferred_failure = (truth != direct).any(axis=1)
    commit_failure = (truth != committed).any(axis=1)
    return (commit_failure & ~deferred_failure).astype(np.uint8) + 2*(deferred_failure & ~commit_failure)
