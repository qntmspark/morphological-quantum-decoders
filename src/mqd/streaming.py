"""Causal rolling-window decoding for toric phenomenological detector increments."""

from collections import deque
from dataclasses import dataclass

import numpy as np

from .codes import Bits, Graph, spacetime_graph
from .confidence import isolated_edge_candidates
from .decoders import MatchingDecoder


@dataclass(frozen=True)
class Commit:
    time: int
    arrival: int
    spatial: Bits
    forward: Bits
    predecoded: int


class RollingDecoder:
    """Consume detector increments and commit the oldest row after a fixed lag.

    Online windows have an open future boundary. A separate terminal operation
    accepts a perfect final readout increment after normal acquisition ends.
    """

    def __init__(
        self, space: Graph, p: float, q: float, shots: int, *, lag: int,
        policy: str = "matching", retention: float = .72, threshold: float = .22,
    ):
        if (space.edges < 0).any() or not 1 <= lag <= 8 or shots < 1:
            raise ValueError("require a toric graph, a lag of 1–8, and a positive shot count")
        if policy not in ("matching", "memoryless", "persistent"):
            raise ValueError("invalid streaming policy")
        if not (0 < p < .5 and 0 < q < .5 and 0 <= retention < 1 and 0 <= threshold <= 1):
            raise ValueError("invalid probabilities or memory settings")
        self.space, self.p, self.q, self.shots = space, p, q, shots
        self.lag, self.policy, self.retention, self.threshold = lag, policy, retention, threshold
        self.observations: deque[Bits] = deque()
        self.contexts: deque[np.ndarray] = deque()
        self.memory = np.zeros((shots, space.nodes))
        self.frame = np.zeros((shots, len(space.edges)), dtype=bool)
        self.arrival = -1
        self.max_rows = 0
        self.closed = False
        self._models: dict[tuple[int, bool], tuple[Graph, MatchingDecoder]] = {}

    @property
    def state_bytes(self) -> int:
        """Bytes of persistent numeric state, excluding matching tables and workspace."""
        return (
            self.frame.nbytes + self.memory.nbytes
            + sum(row.nbytes for row in self.observations)
            + sum(row.nbytes for row in self.contexts)
        )

    def _validate(self, event: Bits) -> None:
        if self.closed or event.shape != self.memory.shape or event.dtype != np.bool_:
            raise ValueError("expected a boolean detector row on an open stream")

    def _model(self, n: int, terminal: bool) -> tuple[Graph, MatchingDecoder]:
        key = (n, terminal)
        if key not in self._models:
            layers = n - int(terminal)
            graph = spacetime_graph(self.space,layers)
            if not terminal:
                edges = graph.edges.copy()
                edges[edges >= n*self.space.nodes] = -1
                graph = Graph(n*self.space.nodes,edges,graph.observables)
            probabilities = np.full(len(graph.edges),self.q)
            probabilities[:layers*len(self.space.edges)] = self.p
            self._models[key] = (graph,MatchingDecoder(graph,probabilities))
        return self._models[key]

    def observe(self, event: Bits) -> Commit | None:
        self._validate(event)
        self.arrival += 1
        self.observations.append(event.copy())
        self.contexts.append(self.memory.copy())
        self.memory *= self.retention
        self.memory += (1-self.retention)*event
        self.max_rows = max(self.max_rows,len(self.observations))
        if len(self.observations) <= self.lag:
            return None
        return self._commit_oldest()

    def _commit_oldest(self) -> Commit:
        n = len(self.observations)
        checks, qubits = self.space.nodes, len(self.space.edges)
        graph, solver = self._model(n,False)
        measured = np.concatenate(tuple(self.observations),axis=1)
        local = np.zeros((self.shots,qubits),dtype=bool)
        if self.policy != "matching":
            first,next_row = self.observations[0],self.observations[1]
            row,edge = isolated_edge_candidates(self.space,first)
            u,v = self.space.edges[edge].T
            credible = ~next_row[row,u] & ~next_row[row,v]
            if self.policy == "persistent":
                history = self.contexts[0]
                credible &= np.maximum(history[row,u],history[row,v]) < self.threshold
            local[row[credible],edge[credible]] = True
            measured[:, :checks] ^= self.space.syndrome(local)
        proposed = solver.decode(measured).corrections
        spatial = proposed[:,:qubits] ^ local
        forward = proposed[:,n*qubits:n*qubits+checks].copy()
        if np.any(self.space.syndrome(spatial) ^ forward ^ self.observations[0]):
            raise RuntimeError("committed chain does not clear the oldest detector row")
        self.frame ^= spatial
        self.observations.popleft()
        self.contexts.popleft()
        self.observations[0] ^= forward
        return Commit(self.arrival-self.lag,self.arrival,spatial,forward,int(local.sum()))

    def finalize(self, perfect_increment: Bits) -> Bits:
        """Close only the remaining window, after the perfect increment arrives."""
        self._validate(perfect_increment)
        if not self.observations:
            raise ValueError("no measured rows before terminal readout")
        graph, solver = self._model(len(self.observations)+1,True)
        source = np.concatenate((*self.observations,perfect_increment),axis=1)
        correction = solver.decode(source).corrections
        if np.any(graph.syndrome(correction) ^ source):
            raise RuntimeError("terminal closure left a detector event")
        prediction = self.space.observable_parities(self.frame) ^ graph.observable_parities(correction)
        self.closed = True
        self.observations.clear()
        self.contexts.clear()
        return prediction
