"""Paired offline detector-graph comparison under measurement and circuit faults."""

import argparse
import csv
from itertools import product
import json
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import pymatching
import stim

from mqd.codes import toric_code, spacetime_graph
from mqd.decoders import MatchingDecoder,ResidualMatching
from mqd.detectors import DetectorWavePredecoder
from mqd.experiment import wilson
from mqd.noise import PauliNoise,sample_faults
from mqd.wave import TaggedDecoder
from v03_holdout import paired_interval


def indices(values):
    return np.flatnonzero(values).tolist()


def row(model,d,rounds,p,q,seed,notes,left,right,source,fallback,left_ns,right_ns):
    n=len(left)
    candidate_only=int((right&~left).sum())
    mwpm_only=int((left&~right).sum())
    lo,hi=paired_interval(candidate_only,mwpm_only,n)
    a,b=wilson(int(right.sum()),n)
    return {
        "model":model,"distance":d,"rounds":rounds,"p":p,"measurement_p":q,
        "seed":seed,"shots":n,"mwpm_failures":int(left.sum()),"tagged_failures":int(right.sum()),
        "tagged_wilson_low":a,"tagged_wilson_high":b,"candidate_only":candidate_only,"mwpm_only":mwpm_only,
        "paired_low":lo,"paired_high":hi,"input_detectors":int(source.sum()),"fallback_detectors":int(fallback.sum()),
        "fallback_shots":int(fallback.any(axis=1).sum()),"mwpm_us_per_shot":left_ns/n/1000,
        "tagged_us_per_shot":right_ns/n/1000,"notes":notes,
    }


def circuit_trials(d,p,seed,shots=2048):
    circuit=stim.Circuit.generated(
        "surface_code:rotated_memory_z",distance=d,rounds=d,
        after_clifford_depolarization=p,before_round_data_depolarization=p,
        before_measure_flip_probability=p,after_reset_flip_probability=p,
    )
    model=circuit.detector_error_model(decompose_errors=True)
    matching=pymatching.Matching.from_detector_error_model(model,enable_correlations=False)
    source,observed=circuit.compile_detector_sampler(seed=seed).sample(shots,separate_observables=True)
    wave=DetectorWavePredecoder(matching,model.num_detectors,model.num_observables)
    start=perf_counter_ns()
    baseline=matching.decode_batch(source).astype(bool)
    split=perf_counter_ns()
    result=wave.decode(source)
    end=perf_counter_ns()
    wave.verify(source,result)
    decoded=(baseline^observed).any(axis=1)
    candidate=(result.observables^observed).any(axis=1)
    archive=None
    if d==5 and p==.004:
        selected=np.flatnonzero(result.partial.any(axis=1) & result.remaining.any(axis=1))
        if len(selected):
            i=selected[0]
            archive={
                "distance":d,"rounds":d,"p":p,"seed":seed,"source":indices(source[i]),
                "after_local":indices(result.remaining[i]),
                "local_edges":[wave.graph.edges[j].tolist() for j in indices(result.partial[i])],
                "fallback_edges":[wave.graph.edges[j].tolist() for j in indices(wave.matching_chain(result.remaining[i]))],
                "detectors":model.get_detector_coordinates(),
                "reported_observables":indices(result.observables[i]),"education_observed":indices(observed[i]),
            }
    guarded=DetectorWavePredecoder(matching,model.num_detectors,model.num_observables,boundary_guard=1)
    begin_guarded=perf_counter_ns()
    expanded=guarded.decode(source)
    end_guarded=perf_counter_ns()
    guarded.verify(source,expanded)
    return [row("stim_rotated",d,d,p,p,seed,"graphlike decomposition; direct boundary guards",decoded,candidate,
                source,result.remaining,split-start,end-split),
            row("stim_expanded_guard",d,d,p,p,seed,"graphlike decomposition; guard expanded one graph edge",decoded,
                (expanded.observables^observed).any(axis=1),source,expanded.remaining,split-start,
                end_guarded-begin_guarded)],archive


def phenomenological(d,seed,shots=2048):
    p,q,rounds=.025,.02,5
    code=toric_code(d)
    graph=spacetime_graph(code.x,rounds)
    rng=np.random.default_rng([seed,d])
    error,_=sample_faults(code,PauliNoise((1.,0.,0.)),rng,p,shots,rounds,q)
    source=graph.syndrome(error)
    weights=np.full(len(graph.edges),q)
    weights[:rounds*code.qubits]=p
    reference=MatchingDecoder(graph,weights)
    local=TaggedDecoder(graph,radius=1,max_component=2,buffer=1)
    hybrid=ResidualMatching(graph,local,reference)
    begin=perf_counter_ns()
    a=reference.decode(source).corrections
    split=perf_counter_ns()
    b=hybrid.decode(source).corrections
    end=perf_counter_ns()
    if graph.syndrome(error^a).any() or graph.syndrome(error^b).any():
        raise RuntimeError("phenomenological correction failed a detector check")
    sent=source^graph.syndrome(local.decode(source).corrections)
    return row("phenomenological_toric",d,rounds,p,q,seed,"perfect terminal readout; offline",
               graph.observable_parities(error^a).any(axis=1),graph.observable_parities(error^b).any(axis=1),
               source,sent,split-begin,end-split)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    rows=[]
    for d,p,seed in product((3,5,7),(.001,.004),(931011,931207)):
        stats,artifact=circuit_trials(d,p,seed)
        rows.extend(stats)
        if artifact is not None and not (args.output/"circuit_case.json").exists():
            (args.output/"circuit_case.json").write_text(json.dumps(artifact,separators=(",",":")),encoding="utf-8")
    rows.extend(phenomenological(d,seed) for d,seed in product((5,7,9),(931011,931207)))
    with (args.output/"results.csv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
