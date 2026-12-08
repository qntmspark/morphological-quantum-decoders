"""A figure template for the first paired toric comparisons."""

from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

STYLES = {
    "mwpm": ("#202634", "o", "-", "MWPM"),
    "adjacent": ("#a33b23", "^", "--", "Adjacent CA"),
    "diffusion": ("#006f78", "s", "-", "Diffusion"),
    "adjacent_mwpm": ("#a33b23", "^", "--", "Adjacent CA + MWPM"),
    "diffusion_mwpm": ("#006f78", "s", "-", "Diffusion + MWPM"),
}


def plot_run(run: Path, output: Path) -> None:
    with (run / "results.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows or {(r["geometry"], int(r["rounds"]), float(r["measurement_p"]))
                    for r in rows} != {("toric", 1, 0.0)}:
        raise ValueError("this figure requires a perfect-syndrome toric run")
    distance = max(int(row["distance"]) for row in rows)
    rows = [row for row in rows if int(row["distance"]) == distance]
    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
        "axes.spines.right": False, "svg.hashsalt": "mqd-toric-pilot-v1",
    }):
        fig, (left, right) = plt.subplots(1, 2, figsize=(9.4, 3.8), layout="constrained")
        for name, (color, marker, line, label) in STYLES.items():
            group = sorted((r for r in rows if r["decoder"] == name), key=lambda r: float(r["data_p"]))
            if not group:
                continue
            p = [float(r["data_p"]) for r in group]
            rates = np.array([float(r["failure_rate"]) for r in group])
            if name == "mwpm" or name.endswith("_mwpm"):
                lower = np.array([float(r["failure_ci_low"]) for r in group])
                upper = np.array([float(r["failure_ci_high"]) for r in group])
                left.errorbar(p, rates, yerr=[np.maximum(0, rates - lower), upper - rates],
                              label=label, color=color, marker=marker, ls=line, lw=1.5, capsize=2)
            else:
                uncleared = [int(r["syndrome_failures"]) / int(r["shots"]) for r in group]
                right.plot(p, uncleared, label=label, color=color, marker=marker, ls=line, lw=1.5)
        fig.suptitle(f"Perfect-syndrome toric decoding, distance {distance}", weight="bold")
        left.set(title="A   Logical failure after syndrome clearance", ylabel="Logical failure rate")
        right.set(title="B   Syndrome remaining after local updates", ylabel="Shots with residual syndrome")
        for axis in (left, right):
            axis.set_ylim(bottom=0)
            axis.set_xlabel("Data fault probability per qubit")
            axis.set_xticks(sorted({float(row["data_p"]) for row in rows}))
            axis.xaxis.set_major_formatter(PercentFormatter(1, decimals=1))
            axis.yaxis.set_major_formatter(PercentFormatter(1))
            axis.grid(axis="y", color="#dce1e7", lw=0.7)
            axis.set_axisbelow(True)
            if axis.get_legend_handles_labels()[0]:
                axis.legend(frameon=False, loc="upper left" if axis is left else "lower right")
        output.parent.mkdir(exist_ok=True, parents=True)
        metadata = {"Date": None} if output.suffix.lower() == ".svg" else None
        fig.savefig(output, dpi=220, metadata=metadata)
        plt.close(fig)
