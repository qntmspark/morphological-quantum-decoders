"""Independent rotated surface-code circuit-level smoke benchmark."""

import argparse
import csv
from pathlib import Path

import pymatching
import stim

from mqd.experiment import wilson


def circuit_trials(distance, p, shots, seed):
    circuit = stim.Circuit.generated(
        "surface_code:rotated_memory_z", distance=distance, rounds=distance,
        after_clifford_depolarization=p, before_round_data_depolarization=p,
        before_measure_flip_probability=p, after_reset_flip_probability=p,
    )
    model = circuit.detector_error_model(decompose_errors=True)
    matching = pymatching.Matching.from_detector_error_model(model)
    detectors, observed = circuit.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    predicted = matching.decode_batch(detectors)
    errors = int((observed != predicted).any(axis=1).sum())
    low, high = wilson(errors, shots)
    return {"distance": distance, "rounds": distance, "p_per_enabled_location": p, "shots": shots,
            "logical_failures": errors, "wilson_low": low, "wilson_high": high, "seed": seed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    rows = [circuit_trials(d, p, 4000, 690175 + d + round(p*1000))
            for d in (3, 5, 7, 9) for p in (0.001, 0.004)]
    args.destination.parent.mkdir(parents=True, exist_ok=True)
    with args.destination.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
