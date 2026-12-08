"""Sampling physical faults independently across qubits and time."""

from dataclasses import dataclass

import numpy as np

from .codes import Bits, CSSCode


@dataclass(frozen=True)
class PauliNoise:
    # Fractions of non-identity draws that are X, Y and Z respectively.
    fractions: tuple[float, float, float]

    def __post_init__(self) -> None:
        if (len(self.fractions) != 3 or any(not 0 <= f <= 1 for f in self.fractions)
                or not np.isclose(sum(self.fractions), 1, rtol=0, atol=1e-12)):
            raise ValueError("Pauli fractions must be three nonnegative values summing to 1")

    def marginals(self, p: float) -> tuple[float, float]:
        x, y, z = self.fractions
        return p * (x + y), p * (y + z)

    def sample(self, rng: np.random.Generator, p: float, shape: tuple[int, ...]) -> tuple[Bits, Bits]:
        x, y, _ = self.fractions
        draw = rng.random(shape)
        is_x = draw < p * x
        is_y = (p * x <= draw) & (draw < p * (x + y))
        is_z = (p * (x + y) <= draw) & (draw < p)
        return is_x | is_y, is_z | is_y


def sample_faults(
    code: CSSCode, noise: PauliNoise, rng: np.random.Generator, p: float, shots: int,
    rounds: int, measurement: float,
) -> tuple[Bits, Bits]:
    if rounds == 1 and measurement == 0:
        return noise.sample(rng, p, (shots, code.qubits))
    data_x, data_z = noise.sample(rng, p, (shots, rounds * code.qubits))
    measured_x = rng.random((shots, rounds * code.x.nodes)) < measurement
    measured_z = rng.random((shots, rounds * code.z.nodes)) < measurement
    return np.concatenate((data_x, measured_x), axis=1), np.concatenate((data_z, measured_z), axis=1)
