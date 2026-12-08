"""Unweighted half-edge growth with union–find and spanning-forest peeling."""

import numpy as np

from .codes import Bits, Graph
from .decoders import DecodeResult


class ClusterGrowth:
    """Offline toric reference with full edge sweeps per growth tick."""

    def __init__(self, graph: Graph):
        if (graph.edges < 0).any():
            raise ValueError("this clustering reference requires a closed graph")
        self.graph = graph
        self._edges = graph.edges.tolist()

    def _decode_one(self, syndrome: Bits) -> Bits:
        if int(syndrome.sum()) % 2:
            raise ValueError("closed toric syndromes must have even parity")
        active = syndrome.tolist()
        nodes = self.graph.nodes
        parent = list(range(nodes))
        size = [1] * nodes
        growth = [0] * len(self._edges)
        forest: list[list[tuple[int,int]]] = [[] for _ in range(nodes)]
        odd_count = sum(active)

        def root(node: int) -> int:
            while parent[node] != node:
                parent[node] = parent[parent[node]]
                node = parent[node]
            return node

        while odd_count:
            completed = []
            changed = False
            for edge, (u,v) in enumerate(self._edges):
                a,b = root(u),root(v)
                if a == b:
                    continue
                increment = int(active[a]) + int(active[b])
                if increment:
                    growth[edge] += increment
                    changed = True
                    if growth[edge] >= 2:
                        completed.append(edge)
            if not changed:
                raise ValueError("an odd component could not reach another defect")
            for edge in completed:
                u,v = self._edges[edge]
                a,b = root(u),root(v)
                if a == b:
                    continue
                if size[a] < size[b]:
                    a,b = b,a
                odd_count -= 2 * (active[a] and active[b])
                active[a] ^= active[b]
                size[a] += size[b]
                parent[b] = a
                forest[u].append((v,edge))
                forest[v].append((u,edge))

        parity = syndrome.copy()
        chain = np.zeros(len(self._edges), dtype=bool)
        visited = np.zeros(nodes, dtype=bool)
        for start in range(nodes):
            if visited[start]:
                continue
            visited[start] = True
            queue = [(start,-1,-1)]
            for node,_,_ in queue:
                for neighbor,edge in forest[node]:
                    if not visited[neighbor]:
                        visited[neighbor] = True
                        queue.append((neighbor,node,edge))
            for node,ancestor,edge in reversed(queue[1:]):
                chain[edge] = parity[node]
                parity[ancestor] ^= parity[node]
        return chain

    def decode(self, syndromes: Bits) -> DecodeResult:
        data = np.asarray(syndromes, dtype=bool)
        if data.ndim != 2 or data.shape[1] != self.graph.nodes:
            raise ValueError("expected a batch of measured syndromes")
        chains = np.zeros((len(data), len(self._edges)), dtype=bool)
        for row in np.flatnonzero(data.any(axis=1)):
            chains[row] = self._decode_one(data[row])
        return DecodeResult(chains)
