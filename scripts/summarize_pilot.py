"""Derive the selected pilot table and verify the zero-diffusion ablation."""

import argparse
import csv
from pathlib import Path


def load(directory: Path) -> dict:
    with (directory / "results.csv").open(encoding="utf-8", newline="") as stream:
        return {
            (int(row["distance"]), float(row["data_p"]), row["decoder"]): row
            for row in csv.DictReader(stream)
        }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("no_diffusion", type=Path)
    parser.add_argument("--distance", type=int, default=13)
    parser.add_argument("--data-p", type=float, default=0.06)
    args = parser.parse_args()
    pilot, ablated = load(args.pilot), load(args.no_diffusion)
    if pilot.keys() != ablated.keys():
        raise ValueError("pilot and ablation need the same grid and decoders")
    metrics = ("shots", "logical_failures", "syndrome_failures", "fallback_shots",
               "candidate_only_failures", "mwpm_only_failures", "correction_edges")
    for (d, p, name), row in ablated.items():
        control = name.replace("diffusion", "adjacent")
        if any(row[key] != pilot[d, p, control][key] for key in metrics):
            raise ValueError(f"ablation mismatch at d={d}, p={p}, decoder={name}")

    print("| Decoder | Syndrome failures | Logical failures | Total failure | Fallback |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for (d, p, name), row in pilot.items():
        if d == args.distance and p == args.data_p:
            print(f"| {name} | {row['syndrome_failures']} | {row['logical_failures']} | "
                  f"{float(row['failure_rate']):.3%} | {int(row['fallback_shots']) / int(row['shots']):.3%} |")
    print()
    for name in ("adjacent_mwpm", "diffusion_mwpm"):
        cells = [row for (_, _, decoder), row in pilot.items() if decoder == name]
        excess = [int(row["candidate_only_failures"]) - int(row["mwpm_only_failures"]) for row in cells]
        print(f"{name} exceeded the MWPM failure count in {sum(n > 0 for n in excess)}/{len(cells)} cells.")
    print("Zero-diffusion ablation reproduced all corresponding control counts.")


if __name__ == "__main__":
    main()
