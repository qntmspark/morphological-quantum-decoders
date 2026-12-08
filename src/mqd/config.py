"""Strict TOML input for fixed-sample, paired comparisons."""

from dataclasses import dataclass
from pathlib import Path
import tomllib

from .decoders import DiffusionRule
from .noise import PauliNoise

DECODERS = ("mwpm", "adjacent", "diffusion", "adjacent_mwpm", "diffusion_mwpm")


@dataclass(frozen=True)
class Experiment:
    geometry: str
    distances: tuple[int, ...]
    probabilities: tuple[float, ...]
    shots: int
    seed: int
    decoders: tuple[str, ...]
    rounds: int = 1
    measurement_probabilities: tuple[float, ...] = (0.0,)
    pauli_fractions: tuple[float, float, float] = (1.0, 0.0, 0.0)
    batch_size: int = 128
    diffusion: DiffusionRule = DiffusionRule()

    def __post_init__(self) -> None:
        if self.geometry not in ("toric", "planar"):
            raise ValueError("geometry must be toric or planar")
        if not self.distances or any(type(d) is not int or d < 3 for d in self.distances):
            raise ValueError("distances must be integers of at least 3")
        for values in (self.probabilities, self.measurement_probabilities):
            if not values or any(type(p) not in (int, float) or not 0 <= p < 0.5 for p in values):
                raise ValueError("probability grids must contain numbers in [0, 0.5)")
        for values in (self.distances, self.probabilities, self.measurement_probabilities, self.decoders):
            if len(set(values)) != len(values):
                raise ValueError("experiment grid entries and decoder names must be unique")
        for value in (self.shots, self.batch_size, self.rounds):
            if type(value) is not int or value < 1:
                raise ValueError("shots, batch_size and rounds must be positive integers")
        if type(self.seed) is not int or self.seed < 0:
            raise ValueError("seed must be a nonnegative integer")
        if "mwpm" not in self.decoders or any(name not in DECODERS for name in self.decoders):
            raise ValueError(f"include mwpm and select decoder names from {DECODERS}")
        if len(self.decoders) > 1 and (
            self.geometry != "toric" or self.rounds != 1 or any(self.measurement_probabilities)
        ):
            raise ValueError("local rules currently support only toric perfect-syndrome experiments")
        PauliNoise(self.pauli_fractions)


def load_config(path: Path) -> Experiment:
    with path.open("rb") as file:
        config = tomllib.load(file)
    for key in ("distances", "probabilities", "decoders", "measurement_probabilities", "pauli_fractions"):
        if key in config:
            config[key] = tuple(config[key])
    config["diffusion"] = DiffusionRule(**config.get("diffusion", {}))
    return Experiment(**config)
