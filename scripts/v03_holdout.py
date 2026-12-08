"""Paired, prespecified code-capacity comparison with independent seed blocks."""

import argparse
from collections import defaultdict
import csv
from itertools import product
import json
from pathlib import Path
from time import perf_counter_ns
import tomllib

import numpy as np
from scipy.stats import beta, binomtest

from mqd.clustering import ClusterGrowth
from mqd.codes import toric_code
from mqd.decoders import DiffusionRule, LocalToricDecoder, MatchingDecoder
from mqd.excitation import Excitation, ExcitableTaggedDecoder
from mqd.experiment import wilson
from mqd.wave import TaggedDecoder


def paired_interval(a, b, n):
    def exact(count):
        return (
            beta.ppf(.0125,count,n-count+1) if count else 0.0,
            beta.ppf(.9875,count+1,n-count) if count<n else 1.0,
        )
    x,y=exact(a)
    v,w=exact(b)
    return x-w,y-v


def sample(code, p, noise, count, seed, burst_fraction):
    rng=np.random.default_rng([seed,code.distance,round(p*1e6),noise=="row_bursts"])
    q=p*(1-burst_fraction) if noise=="row_bursts" else p
    errors=rng.random((count,code.qubits))<q
    if noise=="row_bursts":
        d=code.distance
        centers=rng.random((count,d,d))<p*burst_fraction/2
        errors[:,:d*d]^=(centers ^ np.roll(centers,1,axis=-1)).reshape(count,-1)
    return errors


def classification(graph, errors, correction):
    residual=errors ^ correction
    syndrome_bad=graph.syndrome(residual).any(axis=1)
    failed_logical=(~syndrome_bad) & graph.observable_parities(residual).any(axis=1)
    return syndrome_bad,failed_logical


def recode(graph, local, reference, source):
    begin=perf_counter_ns()
    correction=local.decode(source).corrections
    partial=correction.copy()
    unresolved=source ^ graph.syndrome(correction)
    called=unresolved.any(axis=1)
    split=perf_counter_ns()
    if called.any():
        correction[called]^=reference.decode(unresolved[called]).corrections
    end=perf_counter_ns()
    return partial,correction,called,int(unresolved.sum()),split-begin,end-begin


def cell(cfg,d,p,noise,seed):
    code=toric_code(d)
    graph=code.x
    errors=sample(code,p,noise,cfg["shots_per_seed"],seed,cfg["burst_fraction"])
    sources=graph.syndrome(errors)
    s=cfg["field_steps"]
    settings={"steps":s,"dt":cfg["field_dt"],"source":cfg["source"]}
    guarded=TaggedDecoder(graph,radius=cfg["radius"])
    gated=TaggedDecoder(graph,radius=cfg["radius"],margin=cfg["field_margin"])
    reference=MatchingDecoder(graph,np.full(code.qubits,p))
    methods={
        "mwpm":(reference,False),
        "cluster_growth":(ClusterGrowth(graph),False),
        "v02_diffusion_hybrid":(LocalToricDecoder(d,code.toric_edge_orders[0],DiffusionRule()),True),
        "tagged_greedy_hybrid":(TaggedDecoder(graph,policy="greedy"),True),
        "tagged_certified_hybrid":(guarded,True),
        "tagged_buffered_hybrid":(TaggedDecoder(graph,buffer=2),True),
        "tagged_linear_hybrid":(ExcitableTaggedDecoder(gated,d,Excitation("linear",**settings)),True),
        "tagged_nonlinear_hybrid":(ExcitableTaggedDecoder(gated,d,Excitation("nonlinear",**settings)),True),
    }
    counters={key:defaultdict(int) for key in methods}
    timing={key:[] for key in methods}
    for method,_ in methods.values():
        method.decode(sources[:8])
    size=cfg["batch_size"]
    method_keys=tuple(methods)
    for iteration,start in enumerate(range(0,len(errors),size)):
        fault,source=errors[start:start+size],sources[start:start+size]
        offset=iteration%len(methods)
        compared={}
        for name in method_keys[offset:]+method_keys[:offset]:
            method,hybrid=methods[name]
            stats=counters[name]
            if hybrid:
                partial,correction,called,sent,local_ns,total_ns=recode(graph,method,reference,source)
                local_bad,local_logical=classification(graph,fault,partial)
                stats["local_uncleared"]+=int(local_bad.sum())
                stats["local_logical"]+=int(local_logical.sum())
                stats["local_edges"]+=int(partial.sum())
                stats["fallback_shots"]+=int(called.sum())
            else:
                begin=perf_counter_ns()
                correction=method.decode(source).corrections
                local_ns,total_ns=0,perf_counter_ns()-begin
                sent=int(source.sum()) if name=="mwpm" else 0
            invalid,wrong=classification(graph,fault,correction)
            stats["invalid_final"]+=int(invalid.sum())
            stats["final_logical"]+=int(wrong.sum())
            stats["matching_endpoints"]+=sent
            compared[name]=invalid|wrong
            timing[name].append((len(fault),local_ns,total_ns))
        for name,outcome in compared.items():
            ref=compared["mwpm"]
            counters[name]["candidate_only"]+=int((outcome&~ref).sum())
            counters[name]["mwpm_only"]+=int((ref&~outcome).sum())
        a,b=compared["tagged_nonlinear_hybrid"],compared["tagged_linear_hybrid"]
        counters["tagged_nonlinear_hybrid"]["nonlinear_only"]+=int((a&~b).sum())
        counters["tagged_nonlinear_hybrid"]["linear_only"]+=int((b&~a).sum())
    rows=[]
    for name,counts in counters.items():
        n=len(errors)
        lo,hi=wilson(counts["final_logical"]+counts["invalid_final"],n)
        a,b=counts["candidate_only"],counts["mwpm_only"]
        delta_lo,delta_hi=paired_interval(a,b,n) if name!="mwpm" else (0.,0.)
        rows.append({
            "distance":d,"data_p":p,"noise":noise,"seed":seed,"shots":n,"decoder":name,
            "realized_p":float(errors.mean()),"final_failure":(counts["final_logical"]+counts["invalid_final"])/n,
            "final_logical":counts["final_logical"],"invalid_final":counts["invalid_final"],
            "local_uncleared":counts["local_uncleared"] if methods[name][1] else "",
            "local_logical":counts["local_logical"] if methods[name][1] else "",
            "local_edges":counts["local_edges"] if methods[name][1] else "",
            "fallback_shots":counts["fallback_shots"] if methods[name][1] else "",
            "matching_endpoints":counts["matching_endpoints"],"wilson_low":lo,"wilson_high":hi,
            "candidate_only":a,"mwpm_only":b,"paired_delta":(a-b)/n,
            "paired_low":delta_lo,"paired_high":delta_hi,
            "nonlinear_only":counts["nonlinear_only"] if name=="tagged_nonlinear_hybrid" else "",
            "linear_only":counts["linear_only"] if name=="tagged_nonlinear_hybrid" else "",
        })
    timings=[
        {"distance":d,"data_p":p,"noise":noise,"seed":seed,"decoder":name,"batch":idx,
         "batch_shots":shots,"local_and_residual_ns":local_ns,"end_to_end_ns":total_ns}
        for name,values in timing.items() for idx,(shots,local_ns,total_ns) in enumerate(values)
    ]
    return rows,timings


def write_table(path,rows):
    with path.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    cfg=tomllib.loads(args.config.read_text(encoding="utf-8"))
    args.output.mkdir(parents=True,exist_ok=False)
    rows,timing=[],[]
    for d,p,noise,seed in product(cfg["distances"],cfg["probabilities"],cfg["noise"],cfg["seeds"]):
        stats,times=cell(cfg,d,p,noise,seed)
        rows.extend(stats)
        timing.extend(times)
        print(d,p,noise,seed,flush=True)
    primary=[
        row for row in rows if (row["distance"],row["data_p"],row["noise"],row["decoder"])==
        (cfg["primary_distance"],cfg["primary_probability"],cfg["primary_noise"],"tagged_certified_hybrid")
    ]
    a,b,n=(sum(row[key] for row in primary) for key in ("candidate_only","mwpm_only","shots"))
    summary={"primary":{"shots":n,"candidate_only":a,"mwpm_only":b,"difference":(a-b)/n,
                        "interval":paired_interval(a,b,n),
                        "mcnemar_p":binomtest(a,a+b,.5).pvalue if a+b else 1.},
             "invalid_outputs":sum(row["invalid_final"] for row in rows)}
    write_table(args.output/"results.csv",rows)
    write_table(args.output/"timing.csv",timing)
    (args.output/"config.toml").write_bytes(args.config.read_bytes())
    (args.output/"primary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    if summary["invalid_outputs"]:
        raise RuntimeError("a complete decoder returned an invalid syndrome")


if __name__=="__main__":
    main()
