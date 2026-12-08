"""Compare independently regenerated research artifacts to their committed archives."""

import argparse
import csv
from pathlib import Path

V03 = {
    "v03_exact": ("results.csv", "cases.json", "alternating_rows.csv"),
    "v03_holdout": ("results.csv", "config.toml", "primary.json"),
    "v03_atlas": ("results.csv", "fields.json", "v02_coupling.csv"),
    "v03_detectors": ("results.csv", "circuit_case.json"),
}
V04 = {
    "v04_confidence": ("results.csv", "config.toml", "primary.json", "brier.csv", "coverage.csv",
                       "reliability.csv", "discordances.csv", "examples.json"),
    "v04_stream": ("results.csv", "stream.json"),
    "v04_atlas": ("results.csv",),
    "v04_beliefs": ("results.csv",),
    "v04_theory": ("results.csv", "checks.json", "bounds.csv"),
}
TIMINGS = {
    "v03_detectors/results.csv": ("mwpm_us_per_shot", "tagged_us_per_shot"),
    "v04_confidence/discordances.csv": ("generator_construct_decode_ms",),
    "v04_stream/results.csv": ("p95_us_per_batch_round", "max_us_per_batch_round", "mean_us_per_shot_round"),
    "v04_theory/bounds.csv": ("mean_probe_ns",),
}


def comparable(path, ignored):
    if not ignored:
        return path.read_bytes()
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if not set(ignored) <= set(reader.fieldnames):
            raise ValueError(f"timing columns missing from {path}")
        columns = tuple(key for key in reader.fieldnames if key not in ignored)
        return columns, [tuple(row[key] for key in columns) for row in reader]


def verify(archive, replay, manifest):
    for study, files in manifest.items():
        for name in files:
            relative = f"{study}/{name}"
            ignored = TIMINGS.get(relative, ())
            if comparable(archive / relative, ignored) != comparable(replay / relative, ignored):
                raise AssertionError(f"values differ for {relative}")
            print(relative)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("replay", type=Path)
    parser.add_argument("--baseline", action="store_true", help="verify the v0.3 replay")
    args = parser.parse_args()
    verify(args.archive, args.replay, V03 if args.baseline else V04)


if __name__ == "__main__":
    main()
