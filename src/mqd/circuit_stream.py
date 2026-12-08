"""Causal slices on a prebuilt graphlike circuit detector model."""

from collections import deque
from dataclasses import dataclass

import numpy as np
import pymatching

from .codes import Bits


@dataclass(frozen=True)
class Mechanism:
    nodes: tuple[int, int]
    weight: float
    masks: tuple[int, ...]
    placeholder: bool = False


class CircuitRolling:
    """Consume only successive measured slices of a known circuit graph."""

    def __init__(self, matching: pymatching.Matching, times: np.ndarray, shots: int, lag: int):
        if times.shape != (matching.num_detectors,) or not np.isfinite(times).all() or shots < 1:
            raise ValueError("need one finite prescribed time per detector")
        self.groups = tuple(np.flatnonzero(times==time) for time in np.unique(times))
        self.time = np.empty(len(times),dtype=int)
        for k,group in enumerate(self.groups):
            self.time[group] = k
        self.mechanisms = tuple(
            Mechanism((a,-1 if b is None else b),float(attrs["weight"]),tuple(sorted(attrs["fault_ids"])))
            for a,b,attrs in matching.edges()
        )
        if any(x.weight < 0 or not np.isfinite(x.weight) for x in self.mechanisms):
            raise ValueError("streaming example requires finite nonnegative matching costs")
        span = max((abs(self.time[a]-self.time[b]) for a,b in (m.nodes for m in self.mechanisms) if b >= 0),
                   default=0)
        if type(lag) is not int or lag < max(1, int(span)):
            raise ValueError(f"lag must cover the longest detector edge ({span} slices)")
        self.shots,self.lag = shots,lag
        self.next_time = 0
        self.max_rows = 0
        self.buffer: deque[tuple[int,Bits]] = deque()
        self.observable = np.zeros((shots,matching.num_fault_ids),dtype=bool)
        self.finished = False

    def observe(self, event: Bits) -> Bits | None:
        if self.finished or self.next_time >= len(self.groups):
            raise ValueError("no further detector rows are scheduled")
        expected = (self.shots,len(self.groups[self.next_time]))
        if event.shape != expected or event.dtype != np.bool_:
            raise ValueError(f"expected boolean detector slice of shape {expected}")
        self.buffer.append((self.next_time,event.copy()))
        self.next_time += 1
        self.max_rows = max(self.max_rows,len(self.buffer))
        if len(self.buffer) <= self.lag:
            return None
        return self._decode_window(terminal=False)

    def _decode_window(self, terminal: bool) -> Bits:
        oldest = self.buffer[0][0]
        locations = {
            int(site):(k,j) for k,_ in self.buffer for j,site in enumerate(self.groups[k])
        }
        original = np.concatenate([self.groups[k] for k,_ in self.buffer]).tolist()
        mapped = {v:i for i,v in enumerate(original)}
        candidates: dict[tuple[int,int],Mechanism] = {}
        for m in self.mechanisms:
            a,b = m.nodes
            if a not in mapped and b not in mapped:
                continue
            if a in mapped and b in mapped:
                key = tuple(sorted((mapped[a],mapped[b])))
                option = m
            else:
                inside,outside = (a,b) if a in mapped else (b,a)
                key = (mapped[inside],-1)
                if outside < 0:
                    option = m
                elif not terminal and self.time[outside] >= self.next_time:
                    option = Mechanism(m.nodes,m.weight,m.masks,placeholder=True)
                else:
                    continue
            previous = candidates.get(key)
            if previous is None or (option.weight,option.placeholder) < (previous.weight,previous.placeholder):
                candidates[key] = option
        matcher = pymatching.Matching()
        for label,((a,b),m) in enumerate(candidates.items()):
            if b < 0:
                matcher.add_boundary_edge(a,fault_ids=label,weight=m.weight)
            else:
                matcher.add_edge(a,b,fault_ids=label,weight=m.weight)
        source = np.concatenate([row for _,row in self.buffer],axis=1)
        if matcher.num_detectors != source.shape[1]:
            raise RuntimeError("the circuit window contains an isolated detector")
        proposed = matcher.decode_batch(source).astype(bool)
        changes = np.zeros_like(self.observable)
        parity = np.zeros_like(source)
        for edge,((a,b),m) in enumerate(candidates.items()):
            if not terminal and not any(self.time[v] == oldest for v in m.nodes if v >= 0):
                continue
            if m.placeholder:
                raise RuntimeError("attempted to commit an edge beyond the observed horizon")
            chosen = proposed[:,edge]
            parity[:,a] ^= chosen
            if b >= 0:
                parity[:,b] ^= chosen
            changes[:,list(m.masks)] ^= chosen[:,None]
            if not terminal:
                for node in m.nodes:
                    if node >= 0 and self.time[node] > oldest:
                        k,j = locations[node]
                        self.buffer[k-oldest][1][:,j] ^= chosen
        span = source.shape[1] if terminal else len(self.groups[oldest])
        if np.any(parity[:,:span] ^ source[:,:span]):
            raise RuntimeError("a retired detector row has nonzero residual parity")
        self.observable ^= changes
        if not terminal:
            self.buffer.popleft()
        return changes

    def finalize(self) -> Bits:
        """Finish after all scheduled measurements have arrived, with no future input."""
        if self.finished or self.next_time != len(self.groups) or not self.buffer:
            raise ValueError("terminal closure requires all scheduled slices")
        self._decode_window(terminal=True)
        self.buffer.clear()
        self.finished = True
        return self.observable.copy()
