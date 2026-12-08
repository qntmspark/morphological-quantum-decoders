"""Render deterministic SVG and PNG figures from the archived v0.4 experiments."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

METHODS={"geometry":("Geometry","#08756e","o"),
         "linear":("Linear field","#6a429b","s"),
         "nonlinear":("Nonlinear field","#b94728","^"),
         "patch_posterior":("Exact patch posterior","#263246","D")}


def csv_rows(path):
    with path.open(newline="",encoding="utf-8") as source:
        return list(csv.DictReader(source))


def good_sum(rows,key):
    return sum(float(row[key]) for row in rows)


def calibration(run):
    reliability=csv_rows(run/"v04_confidence"/"reliability.csv")
    coverage=csv_rows(run/"v04_confidence"/"coverage.csv")
    benchmark=csv_rows(run/"v04_confidence"/"results.csv")
    stream=csv_rows(run/"v04_stream"/"results.csv")
    fig,axes=plt.subplots(2,2,figsize=(10,7.4),layout="constrained")
    a,b,c,d=axes.ravel()
    a.plot([0,1],[0,1],ls="--",color="#a49eaa",lw=1)
    for method,(label,color,marker) in METHODS.items():
        targets=[r for r in reliability if r["cell"]=="strings" and r["method"]==method]
        xs,ys=[],[]
        for interval in sorted({float(row["bin_low"]) for row in targets}):
            rows=[r for r in targets if float(r["bin_low"])==interval]
            n=good_sum(rows,"count")
            xs.append(sum(float(r["count"])*float(r["mean_probability"]) for r in rows)/n)
            ys.append(sum(float(r["count"])*float(r["edge_frequency"]) for r in rows)/n)
        a.plot(xs,ys,label=label,color=color,marker=marker,ms=4)
        selected=[r for r in coverage if r["cell"]=="strings" and r["method"]==method]
        x,y,xo,yo=[],[],[],[]
        for gate in sorted({float(row["threshold"]) for row in selected},reverse=True):
            rows=[r for r in selected if float(r["threshold"])==gate]
            accepted=good_sum(rows,"accepted")
            if accepted:
                x.append(accepted/good_sum(rows,"candidates"))
                y.append(good_sum(rows,"accepted_wrong_edges")/accepted)
            xo.append(good_sum(rows,"fallback_detectors"))
            yo.append(good_sum(rows,"logical_failures")/good_sum(rows,"shots"))
        b.plot(x,y,color=color,marker=marker,ms=4)
        c.plot(xo,yo,color=color,marker=marker,ms=4)
    reference=[row for row in benchmark if row["cell"]=="strings" and row["decoder"]=="generator_mwpm"]
    c.scatter(good_sum(reference,"input_detectors"),good_sum(reference,"logical_failures")/good_sum(reference,"shots"),
              marker="*",color="#141823",s=85,label="Generator MWPM",zorder=5)
    a.set(title="A   Edge probability calibration",xlabel="Mean estimated probability",ylabel="Observed edge frequency")
    a.legend(frameon=False,loc="upper left",fontsize=8)
    b.set(title="B   Risk at each commit threshold",xlabel="Candidate coverage",ylabel="Incorrect accepted edges")
    c.set(title="C   Global workload and logical error",xlabel="Detector endpoints sent to matching",ylabel="Logical failure rate")
    c.legend(frameon=False,loc="upper right",fontsize=8)
    for policy,label,color,marker in (("matching","Window MWPM","#263246","D"),
                                      ("memoryless","Memoryless gate","#6a429b","s"),
                                      ("persistent","Persistent gate","#b94728","^")):
        result=[]
        for rounds in (8,16):
            rows=[r for r in stream if r["distance"]=="7" and r["scenario"]=="phenom_strings_sticky"
                  and r["lag"]=="3" and r["method"]==policy and int(r["rounds"])==rounds]
            result.append(good_sum(rows,"failures")/good_sum(rows,"shots"))
        d.plot([8,16],result,label=label,color=color,marker=marker,ms=4)
    d.legend(frameon=False,loc="upper left",fontsize=8)
    d.set(title="D   Sticky-readout streaming",xlabel="Detector rounds before terminal closure",ylabel="Logical failure rate",
          xticks=[8,16])
    for panel in axes.ravel():
        panel.yaxis.set_major_formatter(PercentFormatter(1))
        panel.grid(axis="y",color="#dedbe0")
        panel.set_axisbelow(True)
    for panel in (a,b):
        panel.xaxis.set_major_formatter(PercentFormatter(1))
    fig.suptitle("Confidence, matching traffic and causal recovery",fontsize=16,weight="bold",x=.04,ha="left")
    return fig


def surfaces(run):
    archived=json.loads((run/"v04_confidence"/"examples.json").read_text(encoding="utf-8"))
    source=archived["examples"][1]
    grid=np.arange(7)
    x,y=np.meshgrid(grid,grid)
    fig=plt.figure(figsize=(8.5,4),layout="constrained")
    for i,(mode,title) in enumerate((("linear","A   Matched linear field"),("nonlinear","B   Nonlinear inhibition"))):
        axis=fig.add_subplot(1,2,i+1,projection="3d",box_aspect=(1,1,.64))
        a,b,h=np.asarray(source["fields"][mode][-1])
        overlap=a*b
        axis.plot_surface(x,y,overlap,cmap="magma",edgecolor="#eee5ef",linewidth=.2,vmin=0,vmax=.04)
        coords=np.nonzero(source["syndrome"])
        axis.scatter(coords[1],coords[0],overlap[coords],color="#947544",s=13,depthshade=False)
        axis.set(xlabel="Detector x",ylabel="Detector y",title=title,zlim=(0,.04),zticks=[0,.02,.04])
        axis.view_init(28,-65)
    fig.suptitle("Final tagged overlap for the same detector patch", fontsize=13, weight="bold")
    return fig


def spacetime(run):
    trace = json.loads((run / "v04_stream" / "stream.json").read_text(encoding="utf-8"))
    d, rounds = trace["distance"], trace["rounds"]
    fig = plt.figure(figsize=(9, 4.8), layout="constrained")
    axes = fig.subplots(1, 2, subplot_kw={"projection": "3d"})
    rates = np.array(trace["marginals"])
    xx, tt = np.meshgrid(np.arange(d*d), np.arange(rounds))
    axis = axes[0]
    cloud = axis.scatter(xx % d, xx // d, tt, c=100*rates, cmap="Purples", s=7, depthshade=False)
    fig.colorbar(cloud, ax=axis, location="bottom", shrink=.78, pad=.10, label="X edge marginal (%)")
    axis.set_title("A   Drifting noise hotspot")

    axis = axes[1]
    for time, sites in enumerate(trace["detectors"]):
        y, x = np.divmod(sites, d)
        axis.scatter(x, y, np.full(len(sites), time), color="#ae531c", s=10, depthshade=False)
    for commit in trace["lag3"]["commits"]:
        for site in commit["forward"]:
            y, x = divmod(site, d)
            time = commit["time"]
            axis.plot([x,x], [y,y], [time,time+1], color="#08756e", lw=1.25)
    axis.set_title("B   Arrivals and committed time edges")
    axis.scatter([], [], [], color="#ae531c", s=10, label="Observed defect")
    axis.plot([], [], [], color="#08756e", label="Forward correction")
    axis.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(.5,-.25))
    for axis in axes:
        axis.set(xlabel="Detector x", ylabel="Detector y", zlim=(0, rounds), zticks=[0,4,8,12,16])
        axis.view_init(21, -60)
    fig.suptitle("Observation time in the archived distance-seven stream", fontsize=13, weight="bold")
    return fig


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmarks",type=Path)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    args.destination.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({"axes.spines.top":False,"axes.spines.right":False,"svg.hashsalt":"mqd-v04-figures"}):
        for name,make in (("confidence-and-streaming",calibration),("tagged-overlap",surfaces),
                          ("moving-hotspot",spacetime)):
            figure=make(args.benchmarks)
            vector = args.destination/(name+".svg")
            figure.savefig(vector,metadata={"Date":None})
            lines = vector.read_bytes().splitlines()
            vector.write_bytes(b"\n".join(line.rstrip() for line in lines)+b"\n")
            figure.savefig(args.destination/(name+".png"),dpi=160)
            plt.close(figure)


if __name__=="__main__":
    main()
