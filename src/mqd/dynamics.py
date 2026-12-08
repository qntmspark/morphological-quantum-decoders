"""Nearest-neighbor toric dynamics for syndrome controls and morphology studies."""

from dataclasses import dataclass
from typing import Protocol

import numpy as np
from numpy.typing import NDArray

Field = NDArray[np.float64]


class SyndromeField(Protocol):
    def potential(self, source: Field) -> Field:
        """Map binary syndrome sources on the last two axes to a scalar field."""
        ...


def laplacian(field: Field) -> Field:
    return (
        np.roll(field, 1, -1) + np.roll(field, -1, -1)
        + np.roll(field, 1, -2) + np.roll(field, -1, -2) - 4 * field
    )


@dataclass(frozen=True)
class ScreenedDiffusion:
    steps: int = 8
    horizontal: float = 0.20
    vertical: float = 0.20
    decay: float = 0.15

    def __post_init__(self) -> None:
        coefficients = (self.horizontal, self.vertical, self.decay)
        if type(self.steps) is not int or self.steps < 1 or not all(0 <= x <= 1 for x in coefficients):
            raise ValueError("screened diffusion needs positive steps and coefficients in [0, 1]")
        if 2 * (self.horizontal + self.vertical) + self.decay > 1:
            raise ValueError("explicit stencil requires 2(Dx + Dy) + decay <= 1")

    def potential(self, source: Field) -> Field:
        state = np.zeros_like(source, dtype=float)
        memory = 1 - 2 * (self.horizontal + self.vertical) - self.decay
        for _ in range(self.steps):
            state = (
                source + memory * state
                + self.horizontal * (np.roll(state, 1, -1) + np.roll(state, -1, -1))
                + self.vertical * (np.roll(state, 1, -2) + np.roll(state, -1, -2))
            )
        return state


@dataclass(frozen=True)
class GrayScott:
    feed: float = 0.035
    kill: float = 0.060
    du: float = 0.16
    dv: float = 0.08
    dt: float = 1.0
    steps: int = 8
    injection: float = 0.1

    def __post_init__(self) -> None:
        if not all(np.isfinite(x) and x >= 0 for x in (
            self.feed, self.kill, self.du, self.dv, self.injection,
        )):
            raise ValueError("Gray–Scott rates must be finite and nonnegative")
        if not 0 < self.dt <= 1 or 4 * self.dt * max(self.du, self.dv) > 1:
            raise ValueError("unstable explicit diffusion step")
        if type(self.steps) is not int or self.steps < 1:
            raise ValueError("steps must be a positive integer")

    def step(self, u: Field, v: Field, source: Field | float = 0.0) -> tuple[Field, Field]:
        reaction = u * v * v
        return (
            u + self.dt * (self.du * laplacian(u) - reaction + self.feed * (1 - u)),
            v + self.dt * (
                self.dv * laplacian(v) + reaction - (self.feed + self.kill) * v
                + self.injection * source * (1 - v)
            ),
        )

    def potential(self, source: Field) -> Field:
        u = np.ones_like(source, dtype=float)
        v = np.zeros_like(u)
        for _ in range(self.steps):
            u, v = self.step(u, v, source)
        if not np.isfinite(v).all() or (v < 0).any():
            raise FloatingPointError("unstable Gray–Scott potential")
        return v


@dataclass(frozen=True)
class FitzHughNagumo:
    diffusion: float = 0.2
    dt: float = 0.18
    a: float = 0.7
    b: float = 0.8
    epsilon: float = 0.08

    def step(self, u: Field, v: Field, current: Field | float = 0.0) -> tuple[Field, Field]:
        return (
            u + self.dt * (self.diffusion * laplacian(u) + u - u**3 / 3 - v + current),
            v + self.dt * self.epsilon * (u + self.a - self.b * v),
        )


@dataclass(frozen=True)
class ExcitableWave:
    """Unsigned wave arrivals. This rule supplies no source IDs or pairing claim."""

    steps: int = 8
    refractory: int = 3

    def __post_init__(self) -> None:
        if type(self.steps) is not int or self.steps < 1:
            raise ValueError("steps must be a positive integer")
        if type(self.refractory) is not int or not 1 <= self.refractory < 255:
            raise ValueError("refractory time must be in [1, 254]")

    def step(self, state: NDArray[np.uint8]) -> NDArray[np.uint8]:
        active = state == 1
        incoming = (
            np.roll(active, 1, -1) | np.roll(active, -1, -1)
            | np.roll(active, 1, -2) | np.roll(active, -1, -2)
        )
        return np.where(
            state == 0, incoming, np.where(state == self.refractory + 1, 0, state + 1)
        ).astype(np.uint8)

    def potential(self, source: Field) -> Field:
        state = (source != 0).astype(np.uint8)
        arrivals = state.astype(float)
        for tick in range(1, self.steps + 1):
            state = self.step(state)
            arrivals += (state == 1) / (tick + 1)
        return arrivals
