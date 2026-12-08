"""Timed complete confidence decoding, with known-generator matching as reference."""

import argparse
import csv
from pathlib import Path
from time import perf_counter_ns
import tomllib

import numpy as np

from mqd.codes import toric_code
from mqd.confidence import field_features,geometric_features,isolated_edge_candidates,patches
from mqd.correlated import GeneratorMatching
from v04_confidence import Dataset,noise_model,outcomes,predict,train


def collect(config):
    cfg=tomllib.loads(config.read_text(encoding="utf-8"))
    fit,_,_=train(cfg)
    cell=next(x for x in cfg["cells"] if x["name"]=="strings")
    d=cell["distance"]
    code=toric_code(d)
    graph=code.x
    model,target=noise_model(cell,code,cfg["shared_fraction"])
    solver=GeneratorMatching(graph,model)
    source=graph.syndrome(model.sample(np.random.default_rng(448101),2048))
    methods=("generator_mwpm","geometry","linear","nonlinear")
    timing={key:[] for key in methods}
    rand=np.random.default_rng(613)
    for repetition in range(5):
        for name in rand.permutation(methods):
            for block in source.reshape(-1,128,graph.nodes):
                before=perf_counter_ns()
                if name=="generator_mwpm":
                    solver.predict(block)
                else:
                    row,edges=isolated_edge_candidates(graph,block)
                    patch=patches(d,block,row,edges)
                    geometry=geometric_features(patch,edges>=d*d,target[edges])
                    if name!="geometry":
                        fields=field_features(patch,nonlinear=name=="nonlinear")
                        geometry=np.column_stack((geometry,fields))
                    data=Dataset(block,np.empty(0),row,edges,patch,{name:geometry},np.empty(0))
                    p=predict(fit,name,data)
                    outcomes(graph,data,p,cfg["commit_threshold"],solver,
                             np.zeros((128,graph.observables.shape[0]),dtype=bool))
                timing[name].append((perf_counter_ns()-before)/1000)
    return [{"method":name,"batch":128,"batches":len(times),"median_us":float(np.median(times)),
             "p95_us":float(np.quantile(times,.95)),"max_us":max(times),
             "shots_per_second":128e6/float(np.mean(times))} for name,times in timing.items()]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    rows=collect(args.config)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("x",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
