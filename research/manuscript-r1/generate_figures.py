"""Regenerate the six single-column figures from the v0.7 numerical archive."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from mqd.locality import worst_fault_order
from mqd.observation import toric_masks

INK = "#252638"
FAULT = "#ae4735"
MARK = "#584584"
MATCH = "#237971"
GRID = "#dedde4"
MASK = "#9bc9c2"


def finish(fig, folder, name):
    fig.savefig(folder / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def lattice(ax, x_range, y_range):
    x0, x1 = x_range
    y0, y1 = y_range
    for x in range(x0, x1 + 1):
        ax.plot([x, x], [y0, y1], lw=.42, color=GRID, zorder=0)
    for y in range(y0, y1 + 1):
        ax.plot([x0, x1], [y, y], lw=.42, color=GRID, zorder=0)
    ax.set(xlim=(x0-.34, x1+.34), ylim=(y0-.34, y1+.34), aspect="equal")
    ax.axis("off")


def segment(ax, u, v, color, **style):
    ax.plot(*zip(u, v), color=color, solid_capstyle="round", **style)


def legend(fig):
    fig.legend([Line2D([], [], color=color, lw=2) for color in (FAULT, MARK, MATCH)],
               ["Physical fault", "Commitment", "Matching link"], ncol=3, loc="lower center",
               bbox_to_anchor=(.5, -.012), handlelength=1.0, columnspacing=.9)


def winding(folder, archive):
    row = next(x for x in archive["distances"] if x["distance"] == 7)
    witness = next(x for x in row["witnesses"] if x["kind"] == "one")
    trace = witness["variants"][witness["witness_radius"]]
    assert trace["winding"] == [0]
    fig = plt.figure(figsize=(3.42, 1.93), layout="none")
    ax = fig.add_axes((.055,.31,.52,.51))
    torus = fig.add_axes((.56,.14,.42,.8), projection="3d")
    d = 7
    if not all(0 <= e < d for e in witness["physical"] + trace["correction"]):
        raise ValueError("expected a row witness")
    lattice(ax, (0, d), (-1, 1))
    for group, color in ((trace["fallback"], MATCH), (witness["physical"], FAULT), (trace["commits"], MARK)):
        for e in group:
            segment(ax, (e, 0), (e+1, 0), color, lw=2.4, zorder=3)
    ax.scatter(witness["syndrome"], np.zeros(len(witness["syndrome"])), c=INK, s=9, zorder=4)
    ax.text(0, -.8, "0", ha="center", va="center")
    ax.text(d, -.8, "0", ha="center", va="center")
    ax.set_title("(a) Periodic row", pad=1, loc="left")
    u, v = np.meshgrid(np.linspace(0, 2*np.pi, 66), np.linspace(0, 2*np.pi, 34))
    def xyz(u, v):
        return (2.15 + .76*np.cos(v))*np.cos(u), (2.15 + .76*np.cos(v))*np.sin(u), .76*np.sin(v)
    torus.plot_surface(*xyz(u, v), color="#eeedf4", edgecolor="#d4d2df", linewidth=.20,
                       antialiased=True, shade=False, alpha=.40)
    for group, color in ((trace["fallback"], MATCH), (witness["physical"], FAULT), (trace["commits"], MARK)):
        for e in group:
            arc = np.linspace(2*np.pi*e/d, 2*np.pi*(e+1)/d, 27)
            torus.plot(*xyz(arc, 1.02), color=color, lw=2.1, zorder=8)
    torus.view_init(elev=38, azim=-70)
    torus.set_box_aspect((1, 1, .40), zoom=1.2)
    torus.computed_zorder = False
    torus.axis("off")
    fig.text(.60,.91,"(b) Torus")
    legend(fig)
    finish(fig, folder, "01-winding")


def draw_mask(ax, d, nodes, extent):
    def frame(value):
        return (value + d // 2) % d - d // 2
    a = np.asarray([divmod(node, d) for node in nodes])
    x, y = frame(a[:, 1]), frame(a[:, 0])
    lattice(ax, (-extent, extent+1), (-extent, extent))
    ax.scatter(x, y, s=7, color=MASK, zorder=2, linewidth=0)
    ax.scatter([0, 1], [0, 0], s=14, color=INK, zorder=3, linewidth=0)


def radii(folder):
    fig, axes = plt.subplots(2, 3, figsize=(3.42, 2.48), layout="none")
    fig.subplots_adjust(left=.105, right=.99, bottom=.02, top=.87, wspace=.14, hspace=.37)
    for row, d in zip(axes, (7, 15)):
        for ax, budget in zip(row, (d//2, d//2+1, d)):
            sites = toric_masks(d, budget)["symmetric"]
            draw_mask(ax, d, sites, d//2)
            ax.set_title(f"{len(sites)} sites", pad=1.5)
    for y,d in ((.66,7),(.20,15)):
        fig.text(.034,y,f"d = {d}",rotation="vertical",ha="center",va="center")
    for ax,label in zip(axes[0],("Correction","Coefficient","Matching cost")):
        bounds=ax.get_position()
        fig.text((bounds.x0+bounds.x1)/2,.98,label,ha="center",va="top")
    finish(fig, folder, "02-radii")


def commitments(folder, samples):
    row = next(x for x in samples["witnesses"]
               if x["distance"] == 9 and x["radius"] == 0 and x["cap"] == 2)
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(3.42, 2.10), layout="none",
                                      gridspec_kw={"height_ratios": [1.3, 1]})
    fig.subplots_adjust(left=.075, right=.95, top=.90, bottom=.19, hspace=.52)
    top.set_title("(a) Alternating components", loc="left")
    top.axis("off")
    for x in range(6):
        top.scatter(x, .2, s=13, c=INK, zorder=3)
    for x in (0, 2, 4):
        segment(top, (x, .2), (x+1, .2), MATCH, lw=1.9)
    for x in (1, 3):
        segment(top, (x, .2), (x+1, .2), MARK, lw=1.9)
    top.text(2.5, .57, "Open path", ha="center")
    for i, points in enumerate((((6.3, 0), (7.3, 0)), ((7.3, 0), (7.3, .56)),
                                ((7.3, .56), (6.3, .56)), ((6.3, .56), (6.3, 0)))):
        segment(top, *points, MATCH if not i % 2 else MARK, lw=1.55)
        top.scatter(*points[0], s=10, c=INK, zorder=3)
    top.text(6.8, .78, "Cycle", ha="center")
    top.set(xlim=(-.36, 7.65), ylim=(-.12, .92))
    lattice(bottom, (0, 9), (-1, 1))
    bottom.set_title("(b) Attaining fault and completion", loc="left")
    tail = set(row["recovery"]) - set(row["prefix"])
    for group, color in ((tail, MATCH), (row["prefix"], MARK), (row["physical"], FAULT)):
        for e in group:
            segment(bottom, (e, 0), (e+1, 0), color, lw=2.4)
    bottom.text(0, -.76, "0", ha="center", va="center")
    bottom.text(9, -.76, "0", ha="center", va="center")
    legend(fig)
    finish(fig, folder, "03-commitments")


def coefficients(folder, archive, counts):
    fig = plt.figure(figsize=(3.42, 2.40), layout="constrained")
    layout = fig.add_gridspec(2, 3, height_ratios=(1, 1.1))
    d = 11

    def point(site):
        yy, xx = divmod(site % (d*d), d)
        return ((xx+d//2) % d-d//2, (yy+d//2) % d-d//2)

    cases = (archive["baseline_with_a_split_at_this_mark"][0],
             next(row for row in archive["extra_faults_at_this_mark"] if row["winding"] == 1),
             next(row for row in archive["extra_faults_at_this_mark"] if row["winding"] == 2))
    for i, (label, case) in enumerate(zip(("Straight", "Bent", "Transverse"), cases)):
        ax = fig.add_subplot(layout[0,i])
        lattice(ax, (-3, 4), (-3, 3))
        for e in case["physical"]:
            x, y = point(e)
            v = (x+1, y) if e < d*d else (x, y+1)
            segment(ax, (x, y), v, FAULT, lw=2)
        segment(ax, (0, 0), (1, 0), MARK, lw=2)
        ax.set_title(label, pad=1)
    ax = fig.add_subplot(layout[1,:])
    values = [int(counts[0]["baseline"]), *(int(row["single"]) for row in counts)]
    ax.barh([2, 1, 0], values, color=[INK, FAULT, MATCH], height=.62)
    for y, n in zip([2,1,0], values):
        ax.text(n+30, y, f"{n:,}", va="center")
    ax.set(xlim=(0, 1740), yticks=[2, 1, 0], yticklabels=["MWPM", "Radius 1", "Radius 2"],
           xlabel="Weight-four failures at d = 7")
    ax.grid(axis="x", color=GRID, zorder=0)
    ax.set_axisbelow(True)
    finish(fig, folder, "04-coefficient")


def order(folder):
    fig, axes = plt.subplots(2, 1, figsize=(3.42, 2.58), sharex=True, layout="none")
    fig.subplots_adjust(left=.16, right=.98, top=.97, bottom=.25, hspace=.18)
    radii = list(range(11))
    for ax, d, ticks in zip(axes, (15, 33), ([4,6,8], [9,13,17])):
        for cap, color, style, label in ((1, INK, ":", "Cap 1"), (2, MARK, "-.", "Cap 2"),
                                         (None, MATCH, "-", "Uncapped")):
            ax.step(radii, [worst_fault_order(d,r,cap) for r in radii], where="mid", color=color,
                    ls=style, lw=1.45, marker="o", markersize=2.4, label=label)
        ax.axhline(d//2+1, color=FAULT, lw=.95, ls="--", label="Direct MWPM")
        ax.set(xticks=range(0,11,2), yticks=ticks)
        ax.text(.98,.14,f"d = {d}", ha="right", transform=ax.transAxes)
        ax.grid(axis="y", color=GRID)
    axes[-1].set_xlabel("Guard radius (hops)")
    fig.supylabel("First failing weight", x=.017, y=.60, fontsize=7.2)
    handles, labels = axes[-1].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, loc="lower center", bbox_to_anchor=(.53,.005),
               columnspacing=.95, handlelength=1.5)
    finish(fig, folder, "05-order")


def masks(folder):
    fig, axes = plt.subplots(2, 3, figsize=(3.42, 2.62), layout="none")
    fig.subplots_adjust(left=.115, right=.99, bottom=.03, top=.88, wspace=.13, hspace=.35)
    d = 13
    for row, budget in zip(axes, (6, 7)):
        masks = toric_masks(d, budget)
        reflected = [y*d + (1-x) % d for y,x in (divmod(i,d) for i in masks["asymmetric"])]
        for ax, nodes in zip(row,(masks["symmetric"],reflected,masks["optimized"])):
            draw_mask(ax,d,nodes,4)
            ax.set_title(f"{len(nodes)} sites", pad=1.5)
    for y,budget in ((.66,6),(.21,7)):
        fig.text(.034,y,f"B = {budget}",rotation="vertical",ha="center",va="center")
    for ax,label in zip(axes[0],("Symmetric","One ball","Outgoing optimum")):
        bounds=ax.get_position()
        fig.text((bounds.x0+bounds.x1)/2,.975,label,ha="center",va="top")
    finish(fig, folder, "06-masks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    validation = Path("benchmarks/v07_validation")
    v06 = Path("benchmarks/v06_locality")
    mpl.rcParams.update({"font.size":7.35,"axes.titlesize":7.45,"axes.labelsize":7.2,
                         "legend.fontsize":6.8,"legend.frameon":False,"pdf.fonttype":42,
                         "axes.spines.top":False,"axes.spines.right":False,"text.color":INK,
                         "axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,
                         "axes.edgecolor":INK})
    winding(args.output, json.loads((v06 / "atlas.json").read_text(encoding="utf-8")))
    radii(args.output)
    commitments(args.output, json.loads((validation / "schedules.json").read_text(encoding="utf-8")))
    with (v06 / "leading_d7.csv").open(encoding="utf-8",newline="") as stream:
        coefficients(args.output, json.loads((validation / "leading_structured.json").read_text(encoding="utf-8")),
                     list(csv.DictReader(stream)))
    order(args.output)
    masks(args.output)


if __name__ == "__main__":
    main()
