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
    atlas = subs.add_parser("atlas", help="generate a paired morphology atlas")
    atlas.add_argument("config", type=Path)
    atlas.add_argument("destination", type=Path)
    lab = subs.add_parser("lab", help="assemble the static laboratory from this checkout")
    lab.add_argument("destination", type=Path)
    lab.add_argument("--serve", action="store_true")
    lab.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    if args.command == "run":
        rows = run(load_config(args.config), args.destination)
        print(f"Wrote {len(rows)} rows to {args.destination / 'results.csv'}")
    elif args.command == "plot":
        from .plot import plot_run

        plot_run(args.run, args.output)
    elif args.command == "atlas":
        from .atlas import run_atlas

        run_atlas(args.config, args.destination)
    else:
        from .site import build_site, serve_site

        output = build_site(Path.cwd(), args.destination)
        print(f"Laboratory built at {output}")
        if args.serve:
            serve_site(output, args.port)


if __name__ == "__main__":
    main()
