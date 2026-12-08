"""Adversarial envelopes, relative-boundary cases, and cap stress tests."""

import argparse
import csv
import json
from pathlib import Path
from time import perf_counter_ns

import numpy as np

from mqd.bounded import probe_component
from mqd.codes import planar_code, toric_code, spacetime_graph
from mqd.envelope import adaptive_envelope, relative_support_certificate


def run():
    rows=[]
    for d,w in ((7,2),(9,3),(11,4),(15,6)):
        toric=toric_code(d)
        geom=toric.x
        chain=np.isin(np.arange(len(geom.edges)),np.arange(w))
        syndrome=geom.syndrome(chain)
        measured=tuple(np.flatnonzero(syndrome))
        for minimum in (0,1,2,w):
            result=adaptive_envelope(geom,syndrome,measured,np.full(len(geom.edges),.045),
                max_radius=w,min_radius=minimum)
            delta=chain^result.correction
            rows.append({"model":"toric","distance":d,"weight":w,"minimum_radius":minimum,
                         "returned_radius":result.radius,"assessment":result.reason,
                         "syndrome_clear":int(not geom.syndrome(delta).any()),
                         "logical":int(geom.observable_parities(delta).any()) if not geom.syndrome(delta).any() else ""})
        # Same syndrome via the complementary path. The envelope cannot
        # distinguish this hidden adversary from the low-weight premise.
        complement=np.isin(np.arange(len(geom.edges)),np.arange(w,d))
        np.testing.assert_array_equal(geom.syndrome(complement),syndrome)
        local=adaptive_envelope(geom,syndrome,measured,np.full(len(geom.edges),.045),max_radius=w)
        assert not geom.syndrome(complement^local.correction).any()
        rows.append({"model":"complement_counterexample","distance":d,"weight":d-w,"minimum_radius":0,
                     "returned_radius":local.radius,"assessment":local.reason,"syndrome_clear":1,
                     "logical":int(geom.observable_parities(complement^local.correction).any())})
    graph=planar_code(7).x
    planar={"single_boundary_edge":relative_support_certificate(graph,{0}),
            "opposite_boundaries_same_row":relative_support_certificate(graph,set(range(7)))}
    space=toric_code(7).x
    lifted=spacetime_graph(space,4)
    tube={0,1,len(space.edges),len(space.edges)+1,4*len(space.edges),4*len(space.edges)+1}
    checks={"planar":planar,"spacetime_sample_support":relative_support_certificate(lifted,tube)}
    return rows,checks


def probes():
    rows=[]
    for n in (32,256,4096):
        neighbors={i:tuple(j for j in (i-1,i+1) if 0<=j<n) for i in range(n)}
        per=[]
        start=perf_counter_ns()
        for root in range(n):
            found=probe_component(neighbors,root,4)
            if not found.oversized:
                raise RuntimeError("long path was admitted as a small component")
            per.append(found.expanded)
        elapsed=perf_counter_ns()-start
        rows.append({"component_size":n,"cap":4,"oversize_witness_sites":5,"max_expanded":max(per),
                     "mean_probe_ns":elapsed/n})
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    args.destination.mkdir(parents=True,exist_ok=False)
    rows,checks=run()
    for name,data in (("results",rows),("bounds",probes())):
        with (args.destination/(name+".csv")).open("w",newline="",encoding="utf-8") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    (args.destination/"checks.json").write_text(json.dumps(checks,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
