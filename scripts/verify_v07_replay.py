"""Check exact agreement of archived and independently replayed v0.7 artifacts."""

import argparse
from pathlib import Path

FILES = ("observation.csv", "masks.json", "weighted.json", "schedules.json", "leading_structured.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("replay", type=Path)
    args = parser.parse_args()
    for name in FILES:
        if (args.archive / name).read_bytes() != (args.replay / name).read_bytes():
            raise SystemExit(f"Replay differs: {name}")
        print(f"Reproduced {name}")


if __name__ == "__main__":
    main()
