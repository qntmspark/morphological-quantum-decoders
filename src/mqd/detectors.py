"""Offline conservative predecode on the graph used by a PyMatching DEM solver."""

from dataclasses import dataclass

import numpy as np
import pymatching

from .codes import Bits, Graph
from .wave import TaggedDecoder


@dataclass(frozen=True)
class DetectorResult:
    observables: Bits
    partial: Bits
    remaining: Bits


class DetectorWavePredecoder:
    def __init__(
        self, matching: pymatching.Matching, detector_count: int, observable_count: int,
        *, boundary_guard: int = 0,
    ):
        if detector_count != matching.num_detectors or observable_count != matching.num_fault_ids:
            raise ValueError("the matching graph does not cover the entire detector/observable model")
        self.matching = matching
        edges, masks, weights = [], [], []
        for u, v, attributes in matching.edges():
            ids = attributes["fault_ids"]
            edges.append((u, v if v is not None else -1))
            masks.append([index in ids for index in range(observable_count)])
            weights.append(float(attributes["weight"]))
        if not np.all(np.isfinite(weights)) or min(weights, default=0) < 0:
            raise ValueError("the prototype requires finite nonnegative DEM weights")
        self.graph = Graph(detector_count,np.array(edges,dtype=np.intp),np.array(masks,dtype=bool).T)
        self._edge_id = {tuple(sorted(e)):i for i,e in enumerate(edges)}
        self.local = TaggedDecoder(self.graph,radius=1,buffer=1,max_component=2,boundary_guard=boundary_guard)
        self._eligible = np.ones(len(edges),dtype=bool)
        neighbors = [{v:i for v,i in links} for links in self.local.wave.adjacency]
        for index,(u,v) in enumerate(edges):
            if v < 0:
                self._eligible[index] = False
                continue
            self._eligible[index] = all(
                weights[neighbors[u][w]] + weights[neighbors[v][w]] > weights[index] + 1e-10
                for w in neighbors[u].keys() & neighbors[v].keys()
            )

    def decode(self, syndrome: Bits) -> DetectorResult:
        local = self.local.decode(syndrome).corrections
        # Each admitted component is a single isolated edge. Clearing a rejected
        # candidate therefore removes both the proposed edge and its entire correction.
        local[:, ~self._eligible] = False
        residual = syndrome ^ self.graph.syndrome(local)
        predicted = self.graph.observable_parities(local)
        remaining = residual.any(axis=1)
        if remaining.any():
            predicted[remaining] ^= self.matching.decode_batch(residual[remaining]).astype(bool)
        return DetectorResult(predicted,local,residual)

    def matching_chain(self, syndrome: Bits) -> Bits:
        correction = np.zeros(len(self.graph.edges),dtype=bool)
        for u,v in self.matching.decode_to_edges_array(syndrome):
            correction[self._edge_id[tuple(sorted((int(u),int(v))))]] ^= True
        return correction

    def verify(self, source: Bits, result: DetectorResult) -> None:
        for syndrome,partial,residual,predicted in zip(
            source,result.partial,result.remaining,result.observables,strict=True,
        ):
            correction = partial ^ self.matching_chain(residual) if residual.any() else partial
            if not np.array_equal(self.graph.syndrome(correction),syndrome):
                raise RuntimeError("graphlike correction does not cancel the measured syndrome")
            if not np.array_equal(self.graph.observable_parities(correction),predicted):
                raise RuntimeError("graphlike correction does not reproduce the observable prediction")
