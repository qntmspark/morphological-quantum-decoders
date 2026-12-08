"""Guarded adjacent commitments and metric certificates."""

from dataclasses import dataclass
import operator

import numpy as np
from scipy.sparse.csgraph import shortest_path

from .codes import Bits, Graph


@dataclass(frozen=True)
class GuardedPairs:
    """Batch predecoding with a fixed hop-radius observation guard."""

    graph: Graph
    exterior_check: Bits

    @classmethod
    def build(cls, graph: Graph, radius: int):
        radius = operator.index(radius)
        if radius < 0 or np.any(graph.edges < 0):
            raise ValueError("fixed guard requires nonnegative radius and measured edges")
        hops = np.zeros((graph.nodes, graph.nodes), dtype=bool)
        a,b = graph.edges.T
        hops[a,b] = hops[b,a] = True
        distance = shortest_path(hops, directed=False, unweighted=True)
        checks = np.minimum(distance[a], distance[b]) <= radius
        checks[np.arange(len(a))[:,None],graph.edges] = False
        return cls(graph, checks)

    def candidates(self, source: Bits) -> tuple[np.ndarray, np.ndarray]:
        u,v = self.graph.edges.T
        rows, edges = np.nonzero(source[:,u] & source[:,v])
        clear = ~(source[rows] & self.exterior_check[edges]).any(axis=1)
        return rows[clear], edges[clear]

    def predecode(self, source: Bits, schedule: str, cap: int | None = None) -> Bits:
        """Select ascending edge indices under single, simultaneous or sequential arbitration."""
        if schedule not in ("single", "simultaneous", "sequential"):
            raise ValueError("unknown commitment schedule")
        if cap is not None:
            cap = operator.index(cap)
            if cap < 0:
                raise ValueError("commitment cap must be nonnegative")
        result = np.zeros((len(source),len(self.graph.edges)), dtype=bool)
        if cap == 0:
            return result
        if schedule == "single":
            rows,edges = self.candidates(source)
            _,first = np.unique(rows,return_index=True)
            result[rows[first],edges[first]] = True
            return result
        current = source.copy()
        remaining = np.full(len(source), self.graph.nodes//2 if cap is None else cap, dtype=int)
        if schedule == "simultaneous":
            rows,edges = self.candidates(source)
            for edge in np.unique(edges):
                trials = rows[edges == edge]
                u,v = self.graph.edges[edge]
                take = trials[current[trials,u] & current[trials,v] & (remaining[trials] > 0)]
                result[take,edge] = True
                current[take[:,None],[u,v]] = False
                remaining[take] -= 1
            return result
        while np.any(remaining):
            rows,edges = self.candidates(current)
            enabled = remaining[rows] > 0
            rows,edges = rows[enabled],edges[enabled]
            if not len(rows):
                break
            _,first = np.unique(rows,return_index=True)
            rows,edges = rows[first],edges[first]
            result[rows,edges] = True
            current[rows[:,None],self.graph.edges[edges]] = False
            remaining[rows] -= 1
        return result


def worst_fault_order(distance: int, radius: int, cap: int | None = None) -> int:
    """First failure over disjoint, fixed-radius schedules with up to cap commitments."""
    if distance < 3 or distance % 2 == 0 or radius < 0 or (cap is not None and cap < 0):
        raise ValueError("need odd distance >= 3 and nonnegative radius and cap")
    m = distance//2
    cap = m if cap is None else min(cap,m)
    return min([m+1,*[max(m+1-k,(k+1)*(radius+1)) for k in range(1,cap+1)]])


@dataclass(frozen=True)
class CompletionMetric:
    """Measured path distances and reusable relative-boundary endpoints."""

    graph: Graph
    cost: np.ndarray
    distance: np.ndarray
    boundary_distance: np.ndarray

    @classmethod
    def build(cls, graph: Graph, costs: np.ndarray):
        costs = np.array(costs,dtype=float,copy=True)
        if costs.shape != (len(graph.edges),) or not np.all(np.isfinite(costs) & (costs>0)):
            raise ValueError("expected one finite positive cost per edge")
        a,b = graph.edges.T
        inside = (a>=0)&(b>=0)
        direct = np.full((graph.nodes,graph.nodes),np.inf)
        np.minimum.at(direct,(a[inside],b[inside]),costs[inside])
        np.minimum.at(direct,(b[inside],a[inside]),costs[inside])
        distances = shortest_path(direct,directed=False)
        exit_cost = np.full(graph.nodes,np.inf)
        terminal = (a>=0)^(b>=0)
        np.minimum.at(exit_cost,np.maximum(a[terminal],b[terminal]),costs[terminal])
        boundary = np.min(distances+exit_cost[None,:],axis=1)
        return cls(graph,costs,distances,boundary)

    def split_lower_bound(self, edge: int, observed: Bits, occupied: Bits) -> float:
        """Cheapest two outgoing matches allowed by partial information."""
        edge = operator.index(edge)
        if not 0 <= edge < len(self.cost):
            raise ValueError("edge index is out of range")
        u,v = self.graph.edges[edge]
        if (occupied.shape != observed.shape or observed.shape != (self.graph.nodes,)
                or u < 0 or v < 0 or u == v
                or not (observed[u] and observed[v] and occupied[u] and occupied[v])):
            raise ValueError("candidate endpoints must both be observed measured defects")
        possible = ~observed | occupied
        possible[[u,v]] = False
        outside = np.flatnonzero(possible)
        a = np.r_[self.distance[u,outside],self.boundary_distance[u]]
        b = np.r_[self.distance[v,outside],self.boundary_distance[v]]
        values = a[:,None]+b[None,:]
        values[np.arange(len(outside)),np.arange(len(outside))] = np.inf
        return float(np.min(values))

    def certifies(self, edge: int, observed: Bits, occupied: Bits, budget: float) -> bool:
        """Every optimum uses the observed pair when the stated cost bound holds."""
        if not np.isfinite(budget) or budget < 0:
            raise ValueError("budget must be nonnegative and finite")
        bound = self.split_lower_bound(edge,observed,occupied)
        u,v = self.graph.edges[edge]
        return bool(self.cost[edge] == self.distance[u,v] and bound > budget)
