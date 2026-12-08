"""Causal phenomenological windows and Stim circuit comparators."""

import argparse
import csv
from itertools import product
from pathlib import Path
import json
from time import perf_counter_ns

import numpy as np
import pymatching
import stim

from mqd.circuit_stream import CircuitRolling
from mqd.codes import toric_code,spacetime_graph
from mqd.correlated import (Generator,GeneratorMatching,ParityNoise,controlled_strings,hotspot_marginals,
                            leakage_proxy_readout,sticky_readout)
from mqd.streaming import RollingDecoder
from v03_holdout import paired_interval


def score(name, reference, outcome, seed, distance, scenario, horizon, p, q, **details):
    a,b=int((outcome&~reference).sum()),int((reference&~outcome).sum())
    interval=paired_interval(a,b,len(outcome))
    return {
        "scenario":scenario,"distance":distance,"rounds":horizon,"p":p,"measurement_p":q,"seed":seed,
        "method":name,"shots":len(outcome),"failures":int(outcome.sum()),"reference_failures":int(reference.sum()),
        "candidate_only":a,"reference_only":b,"paired_low":interval[0],"paired_high":interval[1],**details,
    }


def phenom(distance, scenario, seed, horizon, shots=512):
    p,q=.035,.025
    d=distance
    code=toric_code(d)
    graph=code.x
    persistence=.75 if scenario!="independent" else 0.
    data_rng=np.random.default_rng([seed,d,603])
    memory_rng=np.random.default_rng([seed,d,702])
    models=[]
    for time in range(horizon):
        if scenario=="moving_hotspot":
            target=hotspot_marginals(d,p,time//2,spread=1.25)
        else:
            target=p
        models.append(controlled_strings(code,target,length=2 if scenario!="independent" else 1))
    data=np.array([model.sample(data_rng,shots) for model in models])
    faults=(leakage_proxy_readout(memory_rng,shots,horizon,d,q) if scenario=="leakage_proxy" else
            sticky_readout(memory_rng,shots,horizon,graph.nodes,q,persistence))
    truth=np.logical_xor.accumulate(graph.syndrome(data),axis=0)
    measurements=np.concatenate((np.zeros_like(truth[:1]),truth^faults,truth[-1:]),axis=0)
    increments=measurements[1:] ^ measurements[:-1]
    final_data=np.logical_xor.reduce(data,axis=0)
    target=graph.observable_parities(final_data)
    full=spacetime_graph(graph,horizon)
    independent=np.concatenate([*(model.independent for model in models),np.full(horizon*graph.nodes,q)])
    shared=tuple(Generator(tuple(i+k*code.qubits for i in mechanism.edges),mechanism.probability)
                 for k,model in enumerate(models) for mechanism in model.shared)
    solver=GeneratorMatching(full,ParityNoise(independent,shared))
    all_at_once=increments.transpose(1,0,2).reshape(shots,-1)
    offline_prediction=solver.predict(all_at_once)
    solver.verify(all_at_once,offline_prediction)
    offline=(offline_prediction!=target).any(axis=1)
    methods={}
    for lag,policy in product((1,3),("matching","memoryless","persistent")):
        decoder=RollingDecoder(graph,p,q,shots,lag=lag,policy=policy)
        commit_count=0
        timing=[]
        peak=decoder.state_bytes
        for event in increments[:-1]:
            begin=perf_counter_ns()
            proposal=decoder.observe(event)
            timing.append((perf_counter_ns()-begin)/1000)
            peak=max(peak,decoder.state_bytes)
            if proposal is not None:
                commit_count+=proposal.predecoded
        before=perf_counter_ns()
        prediction=decoder.finalize(increments[-1])
        terminal_time=(perf_counter_ns()-before)/1000
        methods[lag,policy]=((prediction!=target).any(axis=1),commit_count,timing,peak,decoder.max_rows,terminal_time)
    results=[]
    for (lag,policy),(failed,edges,timing,peak,rows,terminal_time) in methods.items():
        baseline=methods[lag,"matching"][0]
        results.append(score(policy,baseline,failed,seed,d,"phenom_"+scenario,horizon,p,q,lag=lag,
            max_buffered_rows=rows,numeric_state_bytes_per_shot=peak/shots,candidate_edges=edges,
            p95_us_per_batch_round=float(np.quantile(timing,.95)),max_us_per_batch_round=max(timing),
            mean_us_per_shot_round=(sum(timing)+terminal_time)/(shots*horizon),offline_failures=int(offline.sum())))
    trace={"distance":d,"rounds":horizon,"scenario":scenario,
           "detectors":[np.flatnonzero(frame[0]).tolist() for frame in increments],
           "marginals":[model.exact_marginals()[:d*d].round(7).tolist() for model in models],
           "lag":3,"example_kind":"phenomenological detector increments followed by a separate closure readout"}
    return results,trace


def circuit(d, seed, p, shots=2048):
    rounds=2*d
    raw=stim.Circuit.generated("surface_code:rotated_memory_z",distance=d,rounds=rounds,
        after_clifford_depolarization=p,before_round_data_depolarization=p,
        before_measure_flip_probability=p,after_reset_flip_probability=p)
    dem=raw.detector_error_model(decompose_errors=True)
    source,truth=raw.compile_detector_sampler(seed=seed).sample(shots,separate_observables=True)
    base=pymatching.Matching.from_detector_error_model(dem)
    correlated=pymatching.Matching.from_detector_error_model(dem,enable_correlations=True)
    before=perf_counter_ns()
    reference=(base.decode_batch(source)!=truth).any(axis=1)
    m1=(perf_counter_ns()-before)/1000/shots/rounds
    before=perf_counter_ns()
    paired=(correlated.decode_batch(source,enable_correlations=True)!=truth).any(axis=1)
    m2=(perf_counter_ns()-before)/1000/shots/rounds
    times=np.array([c[-1] for _,c in sorted(dem.get_detector_coordinates().items())])
    span=max(abs(times[a]-times[b]) for a,b,_ in base.edges() if b is not None)
    lag=max(2,int(span))
    stream=CircuitRolling(base,times,shots,lag)
    elapsed=[]
    for observations in stream.groups:
        start=perf_counter_ns()
        stream.observe(source[:,observations])
        elapsed.append((perf_counter_ns()-start)/1000)
    before=perf_counter_ns()
    rolling=(stream.finalize()!=truth).any(axis=1)
    closing=(perf_counter_ns()-before)/1000
    rows=[
        score("offline_mwpm",reference,reference,seed,d,"stim_circuit",rounds,p,p,lag="",
              max_buffered_rows="",numeric_state_bytes_per_shot="",candidate_edges="",
              p95_us_per_batch_round="",max_us_per_batch_round="",mean_us_per_shot_round=m1,
              offline_failures=int(reference.sum())),
        score("offline_correlated",reference,paired,seed,d,"stim_circuit",rounds,p,p,lag="",
              max_buffered_rows="",numeric_state_bytes_per_shot="",candidate_edges="",
              p95_us_per_batch_round="",max_us_per_batch_round="",mean_us_per_shot_round=m2,
              offline_failures=int(reference.sum())),
        score("causal_window",reference,rolling,seed,d,"stim_circuit",rounds,p,p,lag=lag,
              max_buffered_rows=stream.max_rows,numeric_state_bytes_per_shot="",
              candidate_edges="",p95_us_per_batch_round=float(np.quantile(elapsed,.95)),
              max_us_per_batch_round=max(elapsed),mean_us_per_shot_round=(sum(elapsed)+closing)/(shots*rounds),
              offline_failures=int(reference.sum()))
    ]
    return rows


def table(path,rows):
    with path.open("w",newline="",encoding="utf-8") as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def annotate_example(trace):
    code=toric_code(trace["distance"])
    events=np.zeros((len(trace["detectors"]),1,code.x.nodes),dtype=bool)
    for k,indices in enumerate(trace["detectors"]):
        events[k,0,indices]=True
    for lag in (1,3):
        stream=RollingDecoder(code.x,.035,.025,1,lag=lag,policy="persistent")
        commits=[]
        for event in events[:-1]:
            item=stream.observe(event)
            if item is not None:
                commits.append({"time":item.time,"arrival":item.arrival,
                    "spatial":np.flatnonzero(item.spatial[0]).tolist(),
                    "forward":np.flatnonzero(item.forward[0]).tolist(),"predecoded":item.predecoded})
        trace[f"lag{lag}"]={"commits":commits,
            "terminal_prediction":np.flatnonzero(stream.finalize(events[-1])[0]).tolist()}
    return trace


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    args.destination.mkdir(parents=True,exist_ok=False)
    rows,example=[],None
    for d,scenario,seed,horizon in product((5,7),("independent","strings_sticky","moving_hotspot"),(446101,446117),(8,16)):
        result,trace=phenom(d,scenario,seed,horizon)
        rows.extend(result)
        if (d,scenario,horizon)==(7,"moving_hotspot",16) and example is None:
            example=trace
        print("phenom",d,scenario,seed,horizon,flush=True)
    for d,p,seed in product((3,5,7),(.002,.006),(447101,447117)):
        rows.extend(circuit(d,seed,p))
        print("circuit",d,p,seed,flush=True)
    for seed in (446101,446117):
        result,_=phenom(7,"leakage_proxy",seed,16)
        rows.extend(result)
    table(args.destination/"results.csv",rows)
    (args.destination/"stream.json").write_text(json.dumps(annotate_example(example),separators=(",",":")),
                                                encoding="utf-8")


if __name__=="__main__":
    main()
