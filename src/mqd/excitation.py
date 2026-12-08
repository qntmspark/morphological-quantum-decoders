"""Matched syndrome-driven linear and excitable fields for route arbitration."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .codes import Bits
from .decoders import DecodeResult
from .dynamics import laplacian
from .wave import TaggedDecoder


@dataclass(frozen=True)
class Excitation:
    """Two-channel explicit stencil. The cubic term is the treatment."""

    mode: str
    steps: int = 12
    dt: float = 0.18
    source: float = 0.8
    diffusion: float = 0.20

    def __post_init__(self) -> None:
        if self.mode not in ("linear", "nonlinear"):
            raise ValueError("mode must be linear or nonlinear")
        if type(self.steps) is not int or not 1 <= self.steps <= 64:
            raise ValueError("steps must be an integer from 1 to 64")
        if not (0 < self.dt <= 0.25 and 0 <= self.source <= 2 and 0 <= self.diffusion <= 1):
            raise ValueError("integration settings outside the supported range")

    def potential(self, syndrome: Bits, d: int) -> NDArray:
        source = syndrome.astype(float).reshape(-1, d, d)
        u = np.zeros_like(source)
        v = np.zeros_like(source)
        # Both controls linearize about the same stable resting fixed point.
        rest = -1.199408035244783
        drive = self.source * source
        for _ in range(self.steps):
            linear = (1 - rest**2) * u
            cubic = rest * u**2 + u**3 / 3 if self.mode == "nonlinear" else 0.0
            next_u = u + self.dt * (self.diffusion * laplacian(u) + linear - cubic - v + drive)
            v = v + self.dt * 0.08 * (u - 0.8 * v)
            u = next_u
        u = u.reshape(syndrome.shape)
        if not np.isfinite(u).all():
            raise FloatingPointError("non-finite excitation field")
        # A fixed pointwise compression gives both models a shared score scale.
        return u / (1 + np.abs(u))


class ExcitableTaggedDecoder:
    def __init__(self, decoder: TaggedDecoder, distance: int, excitation: Excitation):
        if decoder.graph.nodes != distance**2 or (decoder.graph.edges < 0).any():
            raise ValueError("this excitation control requires a periodic square detector grid")
        self.decoder, self.distance, self.excitation = decoder, distance, excitation

    def decode(self, syndromes: Bits) -> DecodeResult:
        return self.decoder.decode(syndromes, self.excitation.potential(syndromes, self.distance))
