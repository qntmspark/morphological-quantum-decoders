"""Publication plates generated from the archived ambiguity and risk experiments."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.collections import LineCollection
from matplotlib.ticker import PercentFormatter
import numpy as np

PALETTE = {"geometry":"#13756c","linear":"#654399","nonlinear":"#b4432e","belief":"#9a6518"}
DISPLAY = {"geometry":"Geometry + margin","linear":"Linear","nonlinear":"Nonlinear","belief":"Local BP"}


def csv_file(root, name):
    with (root/name).open(newline="",encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def torus_axis(axis, record):
    d = record["distance"]
    selected = record["cases"][0]
    def coords(x,y):
        u,v = x*2*np.pi/d,y*2*np.pi/d
        r = 2.1+.66*np.cos(v)
        return r*np.cos(u),r*np.sin(u),.66*np.sin(v)
    colors_ = ["#b4432e","#654399"]
    for y in range(d):
        for x in range(d):
            for direction in range(2):
                tick = np.linspace(0,1,18)
                xx,yy = (x+tick,y) if direction==0 else (x,y+tick)
                e = direction*d*d+y*d+x
                key = next((i for i,k in enumerate(("fault","forced")) if e in selected[k]),None)
                axis.plot(*coords(xx,yy),color="#aaa1ae" if key is None else colors_[key],
                          linewidth=.6 if key is None else 3)
    for site in record["visible"]:
        y,x = divmod(site,d)
        axis.scatter(*coords(x,y),s=7,color="#6b5272",depthshade=False)
    for site in selected["syndrome"]:
        y,x = divmod(site,d)
        axis.scatter(*coords(x,y),s=35,color="#e6a33d" if site==0 else "#b4432e",depthshade=False)
    axis.view_init(33,49)
    axis.set_box_aspect((1,1,.5),zoom=1.2)
    axis.set_axis_off()
    axis.set_title("A  Frozen edge on a torus",loc="left")


def planar_axis(axis, record):
    d = record["distance"]
    highlight = {edge:color for block,color in zip(record["supports"],["#9a6518","#b4432e"],strict=True)
                 for edge in block}
    lines,shades,widths = [],[],[]
    for i,(a,b) in enumerate(record["edges"]):
        y = max(a,b)//(d-1)
        line = [(0,y) if a<0 else (a%(d-1)+1,a//(d-1)),(d,y) if b<0 else (b%(d-1)+1,b//(d-1))]
        lines.append(line);shades.append(highlight.get(i,"#d1c8d0"));widths.append(3 if i in highlight else .9)
    axis.add_collection(LineCollection(lines,colors=shades,linewidths=widths))
    axis.scatter(*np.meshgrid(range(1,d),range(d)),s=8,c="#66566b")
    axis.vlines([0,d],-.25,d-.75,color="#786681",lw=2)
    axis.set(xlim=(-.32,d+.32),ylim=(d-.65,-.35),aspect="equal")
    axis.set_axis_off()
    axis.set_title("B  Individually safe supports",loc="left")
    axis.text(d/2,d-.47,"Union connects relative boundaries",ha="center",fontsize=8)


def causal_axis(axis, data):
    d = data["distance"]
    for t in range(data["slices"]):
        x,y = np.meshgrid(range(d),range(d))
        color = np.where(np.isin(y*d+x,data["visible"]),"#aa97bf","#e1dce3")
        axis.scatter(x.ravel(),y.ravel(),np.full(d*d,t),c=color.ravel(),s=4,depthshade=False)
    for key,color,mark in (("observed","#9a6518","o"),("exterior","#b4432e","D")):
        for event in data["cases"][0][key]:
            t,i = divmod(event,d*d)
            y,x = divmod(i,d)
            axis.scatter(x,y,t,c=color,s=42,marker=mark,depthshade=False)
    axis.set(xlabel="x",ylabel="y",zlabel="Slice",zticks=[0,1,2,3],xticks=[0,3,6],yticks=[0,3,6])
    axis.set_box_aspect((1,1,1))
    axis.view_init(23,-62)
    axis.set_title("C  Causal observation cylinder",loc="left")


def geometry(run):
    witnesses = json.loads((run/"v05_oracle/witnesses.json").read_text(encoding="utf-8"))
    record = next(x for x in witnesses["toric"] if x["distance"]==7 and x["radius"]==2)
    fig = plt.figure(figsize=(10,3.4),layout="constrained")
    torus_axis(fig.add_subplot(1,3,1,projection="3d"),record)
    planar_axis(fig.add_subplot(1,3,2),witnesses["planar"])
    causal_axis(fig.add_subplot(1,3,3,projection="3d"),witnesses["spacetime"])
    fig.suptitle("Identical local observations and different recovery constraints",weight="bold",fontsize=13)
    return fig


def numerical(run):
    fig, axes = plt.subplots(2,2,figsize=(9.3,7.1),layout="constrained")
    a,b,c,d = axes.ravel()
    posteriors = json.loads((run/"v05_oracle/posterior.json").read_text(encoding="utf-8"))
    for i,footprint in enumerate(("local","full")):
        row = next(x for x in posteriors if x["name"]=="toric_correlated_"+footprint)
        a.bar(np.arange(4)+(i-.5)*.32,row["class_mass"],width=.32,
              label=footprint.capitalize(),color=("#645399","#d79456")[i])
    a.set(xticks=range(4),xticklabels=["00","10","01","11"],xlabel="Class relative to reference",
          ylabel="Conditional mass",title="A  Exact toric posterior")
    a.legend(frameon=False)
    a.yaxis.set_major_formatter(PercentFormatter(1))

    atlas = csv_file(run,"v05_oracle/exchange_atlas.csv")
    distances = sorted({int(r["distance"]) for r in atlas})
    radius = sorted({int(r["radius"]) for r in atlas})
    flag = np.array([int(row["guarantees_minimum_cost"]) for row in atlas]).reshape(len(distances),len(radius))
    b.imshow(flag,cmap=colors.ListedColormap(["#e5c3b6","#33857a"]),aspect="auto",origin="lower",vmin=0,vmax=1)
    first = flag.argmax(axis=1)
    b.scatter(first,np.arange(len(first)),color="#181827",s=10)
    b.set(xticks=np.arange(len(radius)),xticklabels=radius,yticks=np.arange(len(distances)),yticklabels=distances,
          xlabel="Guard radius",ylabel="Distance",title="B  Exchange certificate envelope")
    b.text(.03,.95,"Counterexample exists",transform=b.transAxes,ha="left",va="top",fontsize=8)
    b.text(.97,.07,"Certified",transform=b.transAxes,ha="right",va="bottom",fontsize=8,color="white")

    risk = csv_file(run,"v05_risk/risk.csv")
    for name,color in PALETTE.items():
        values = [x for x in risk if x["cell"]=="strings" and x["kind"]=="grid" and x["method"]==name]
        def aggregate(part,key):
            return sum(int(x[key]) for x in part)
        pairs = []
        for gate in sorted({float(x["cutoff"]) for x in values}):
            rows = [x for x in values if float(x["cutoff"])==gate]
            pairs.append((aggregate(rows,"accepted")/aggregate(rows,"proposals"),
                          (aggregate(rows,"harmful")-aggregate(rows,"beneficial"))/aggregate(rows,"shots")))
        c.plot(*np.array(pairs).T,"o-",ms=3,lw=1.5,color=color,label=DISPLAY[name])
    c.set(xlabel="Accepted candidate fraction",ylabel="Excess logical risk",title="C  Selective commitment on strings")
    c.xaxis.set_major_formatter(PercentFormatter(1))
    c.yaxis.set_major_formatter(PercentFormatter(1))
    c.legend(frameon=False,fontsize=8)

    exact = csv_file(run,"v05_exact/leading_mwpm.csv")
    distances = [int(row["distance"]) for row in exact]
    leading = [int(row["leading_coefficient"]) for row in exact]
    d.semilogy(distances,leading,"o-",color="#654399")
    for row,x,y in zip(exact,distances,leading,strict=True):
        order = int(row["minimum_failing_order"])
        d.annotate(f"$p^{order}$",(x,y),xytext=(0,6),textcoords="offset points",ha="center",fontsize=8)
    d.set(xticks=distances,xlabel="Odd toric distance",ylabel="Leading failure coefficient",
          title="D  Exact independent-noise order")
    for axis in (a,c,d):
        axis.grid(axis="y",color="#ded8e1",lw=.7)
        axis.set_axisbelow(True)
    fig.suptitle("From local ambiguity to logical failure risk",weight="bold",fontsize=13)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmarks",type=Path)
    parser.add_argument("destination",type=Path)
    opts = parser.parse_args()
    opts.destination.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({"axes.spines.top":False,"axes.spines.right":False,
                         "svg.hashsalt":"mqd-v05", "font.size":9}):
        for name, render in (("ambiguity", geometry), ("evidence", numerical)):
            figure = render(opts.benchmarks)
            out = opts.destination/(name+".svg")
            figure.savefig(out,metadata={"Date":None})
            out.write_bytes(b"\n".join(line.rstrip() for line in out.read_bytes().splitlines())+b"\n")
            figure.savefig(opts.destination/(name+".png"),dpi=180)
            plt.close(figure)


if __name__ == "__main__":
    main()
