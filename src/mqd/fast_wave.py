"""Vectorized execution of the unbuffered toric certificate."""

import numpy as np

from .codes import Bits, CSSCode
from .decoders import DecodeResult
from .wave import TaggedDecoder


class FastToricTagged:
    """Resolve batches with only isolated vertices and pairs using NumPy."""

    def __init__(self, code: CSSCode, sector: str = "x"):
        if code.geometry != "toric" or code.distance < 5 or sector not in ("x","z"):
            raise ValueError("expected a toric code of distance at least five and one CSS sector")
        self.graph = code.x if sector == "x" else code.z
        self.reference = TaggedDecoder(self.graph)
        self.neighbors = np.array([[v for v,_ in edges] for edges in self.reference.wave.adjacency])
        self.u,self.v = self.graph.edges.T
        second, paths = [], []
        for source in range(self.graph.nodes):
            arrivals = self.reference.wave.propagate(source)
            sites = sorted(v for v,hit in arrivals.items() if hit.tick == 2)
            second.append(sites)
            paths.append([
                min(tuple(sorted(path)) for path in self.reference.wave.paths(arrivals,v)) for v in sites
            ])
        self.second,self.paths = np.array(second),np.array(paths)

    def decode(self, syndromes: Bits) -> DecodeResult:
        if syndromes.ndim != 2 or syndromes.shape[1] != self.graph.nodes:
            raise ValueError("expected a batch with one column per detector")
        # A graph of induced active vertices with maximum degree one has no
        # component that requires enumerating competing adjacent matchings.
        degrees = np.zeros(syndromes.shape,dtype=np.uint8)
        for neighbors in self.neighbors.T:
            degrees += syndromes[:,neighbors]
        hard = (syndromes & (degrees>1)).any(axis=1)
        correction = np.zeros((len(syndromes),len(self.graph.edges)),dtype=bool)
        if hard.any():
            correction[hard] = self.reference.decode(syndromes[hard]).corrections
        fast = ~hard
        source = syndromes[fast]
        degree = degrees[fast]
        partial = source[:,self.u] & source[:,self.v]
        row,site = np.nonzero(source & (degree==0))
        if len(row):
            second = self.second[site]
            hits = source[row[:,None],second]
            unique = hits.sum(axis=1)==1
            position = hits.argmax(axis=1)
            target = second[np.arange(len(row)),position]
            reciprocal = np.full(source.shape,-1,dtype=np.intp)
            reciprocal[row[unique],site[unique]] = target[unique]
            chosen = unique & (site<target) & (reciprocal[row,target]==site)
            paths = self.paths[site[chosen],position[chosen]]
            np.logical_xor.at(partial,(np.repeat(row[chosen],2),paths.ravel()),True)
        correction[fast] = partial
        return DecodeResult(correction)
