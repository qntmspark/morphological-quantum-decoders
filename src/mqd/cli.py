"""Command-line entry points for reproducible runs and figures."""

import argparse
from pathlib import Path

from .config import load_config
from .experiment import run


def main() -> None:
    parser = argparse.ArgumentParser(prog="mqd")
    subs = parser.add_subparsers(dest="command", required=True)
    bench = subs.add_parser("run", help="run a paired experiment from a TOML configuration")
    bench.add_argument("config", type=Path)
    bench.add_argument("destination", type=Path)
    figure = subs.add_parser("plot", help="plot one perfect-syndrome toric comparison")
    figure.add_argument("run", type=Path)
    figure.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "run":
        rows = run(load_config(args.config), args.destination)
        print(f"Wrote {len(rows)} rows to {args.destination / 'results.csv'}")
    else:
        from .plot import plot_run

        plot_run(args.run, args.output)


if __name__ == "__main__":
    main()
