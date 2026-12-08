"""A causal syndrome filter followed by bounded local correction."""

from dataclasses import dataclass

import numpy as np

from .codes import Bits, Graph
from .decoders import Decoder


@dataclass
class SyndromeMemory:
    """Consume one measured syndrome round with no access to a future readout."""

    graph: Graph
    local: Decoder
    shots: int
    retention: float
    threshold: float = 0.55

    def __post_init__(self) -> None:
        if not 0 <= self.retention < 1 or not 0 <= self.threshold <= 1:
            raise ValueError("invalid memory retention or threshold")
        self._memory = np.zeros((self.shots, self.graph.nodes), dtype=float)

    def advance(self, measured: Bits) -> Bits:
        if measured.shape != self._memory.shape:
            raise ValueError("measured syndrome shape differs from memory")
        self._memory = self.retention*self._memory + (1-self.retention)*measured
        credible = measured & (self._memory >= self.threshold)
        correction = self.local.decode(credible).corrections
        # Move the persistent evidence along the actual correction's binary boundary.
        # This prevents evidence for an old syndrome from acting as a fresh measurement.
        self._memory[self.graph.syndrome(correction)] = 0
        return correction
