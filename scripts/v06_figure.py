"""Reproducible poster panel from the archived guard atlas and exact leading census."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def table(path):
    with path.open(encoding="utf-8",newline="") as read:
        return list(csv.DictReader(read))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",type=Path)
    args = parser.parse_args()
    source = args.dataset
    row = table(source/"observation.csv")
    distance = [int(x["distance"]) for x in row]
    exact = table(source/"leading_d7.csv")
    styles = [("cost","#483479","Matching cost"),("coefficient","#aa422e","Leading coefficient"),
              ("correction","#18796c","Low-weight correction")]
    with plt.rc_context({"axes.spines.top":False,"axes.spines.right":False,
                         "svg.hashsalt":"mqd-v06","font.size":9}):
        fig,(a,b,c) = plt.subplots(1,3,figsize=(11.1,3.65),layout="constrained")
        for key,color,label in styles:
            a.plot(distance,[int(x[key+"_radius"]) for x in row],"o-",color=color,label=label,ms=3.5)
            b.plot(distance,[int(x[key+"_sites"]) for x in row],"o-",color=color,label=label,ms=3.5)
        b.plot(distance,[int(x["partial_budget_sites"]) for x in row],color="#aa751e",ls="--",label="Asymmetric")
        charts = [int(exact[0]["baseline"]),*[int(x["single"]) for x in exact]]
        c.bar(range(3),charts,color=["#817a8b","#18796c","#aa422e"],width=.58)
        for x,n in enumerate(charts):
            c.text(x,n+27,f"{n:,}",ha="center")
        c.set(xticks=[0,1,2],xticklabels=["MWPM","Radius 1","Radius 2"],ylim=(0,1670),
              ylabel="Weight-four logical failures",title="C   Exact distance-seven census")
        a.set(title="A   Minimum symmetric radius",xlabel="Odd toric distance",ylabel="Guard radius (hops)")
        b.set(title="B   Detector observations",xlabel="Odd toric distance",ylabel="Sites in the guard")
        for axis in (a,b):
            axis.set_xticks(distance[::2])
        for axis in (a,b,c):
            axis.grid(axis="y",color="#d9d4df",lw=.7)
            axis.set_axisbelow(True)
        a.legend(frameon=False,fontsize=8)
        b.legend(frameon=False,fontsize=8,loc="upper left")
        fig.suptitle("Guard locality and the leading logical failure count",weight="bold",fontsize=13)
        vector = source/"locality-bound.svg"
        fig.savefig(vector,metadata={"Date":None})
        vector.write_bytes(b"\n".join(line.rstrip() for line in vector.read_bytes().splitlines())+b"\n")
        fig.savefig(source/"locality-bound.png",dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    main()
