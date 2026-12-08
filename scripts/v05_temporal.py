"""Exploratory causal first-retirement risk under sticky measurement faults."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np

from mqd.codes import toric_code
from mqd.commitment import logical_counterfactual
from mqd.confidence import BinaryScore, calibration_feature, field_features, patches
from mqd.correlated import controlled_strings, sticky_readout
from mqd.streaming import RollingDecoder
from v04_confidence import table
from v05_risk import geometry_inputs, proposal


def replay(graph, events, closure, lag):
    solver = RollingDecoder(graph,.035,.025,len(closure),lag=lag)
    for event in events:
        solver.observe(event)
    return solver.finalize(closure)


def context(distance, measured_prefix, shot, edge):
    patches_at_time = np.array([patches(distance,row,shot,edge) for row in measured_prefix])
    merged = np.any(patches_at_time,axis=0)
    summaries = np.column_stack([patches_at_time[1:].sum(axis=(0,2,3)),
                                 patches_at_time[1:,:,3,3:5].sum(axis=(0,2)),
                                 np.logical_and(patches_at_time[:-1],patches_at_time[1:]).sum(axis=(0,2,3))])
    return patches_at_time[0], merged, summaries


def simulate(seed, lag, persistence, shots):
    distance, rounds = 7, 8
    code = toric_code(distance)
    graph = code.x
    rng = np.random.default_rng([seed,996])
    model = controlled_strings(code,.035,length=3,share=.65)
    physical = model.sample(rng,rounds*shots).reshape(rounds,shots,code.qubits)
    readout = sticky_readout(rng,shots,rounds,graph.nodes,.025,persistence)
    truth = graph.observable_parities(np.logical_xor.reduce(physical,axis=0))
    binary = np.logical_xor.accumulate(graph.syndrome(physical),axis=0)
    measured = np.concatenate([np.zeros_like(binary[:1]),binary^readout,binary[-1:]],axis=0)
    increments = measured[1:] ^ measured[:-1]
    first = increments[0]
    selected, edge = proposal(graph,first,rng.permutation(code.qubits))
    here, relevant, history = context(distance,increments[:lag+1],selected,edge)
    memoryless = geometry_inputs(here,edge,code,.035)
    geometry = np.column_stack([memoryless,history])
    predictors = {"memoryless_geometry":memoryless,"geometry":geometry}
    for name in ("linear","nonlinear"):
        predictors[name] = np.column_stack([geometry,field_features(relevant,nonlinear=name=="nonlinear")])

    # This is a counterfactual for the first retirement. No prior matching
    # commitment exists and matching has no history-dependent local policy.
    deferral = replay(graph,increments[:-1],increments[-1],lag)
    alternate = increments[:,selected].copy()
    alternate[0,np.arange(len(selected))[:,None],graph.edges[edge]] ^= True
    committed = replay(graph,alternate[:-1],alternate[-1],lag)^graph.observables.T[edge]
    labels = logical_counterfactual(truth[selected],deferral[selected],committed)
    return labels,predictors,int((deferral!=truth).any(axis=1).sum())


def run():
    rows = []
    for persistence,lag in product((0.,.75),(1,3)):
        training,first,_ = simulate(550703,lag,persistence,2048)
        calibration,second,_ = simulate(550709,lag,persistence,2048)
        tests = [(seed,*simulate(seed,lag,persistence,1024)) for seed in (550717,550721)]
        for method in first:
            fit = []
            for label in (1,2):
                score = BinaryScore.train(first[method],training==label)
                calibrator = BinaryScore.train(calibration_feature(score.predict(second[method])),calibration==label)
                fit.append((score,calibrator))
            for seed,labels,points,baseline in tests:
                p = np.column_stack([cal.predict(calibration_feature(score.predict(points[method])))
                                     for score,cal in fit])
                p /= np.maximum(p.sum(axis=1,keepdims=True),1)
                full = np.column_stack([1-p.sum(axis=1),p])
                select = p[:,0]-p[:,1] <= 0
                harm = int((select & (labels==1)).sum())
                benefit = int((select & (labels==2)).sum())
                rows.append({"persistence":persistence,"lag":lag,"seed":seed,"method":method,
                             "shots":1024,"proposals":len(labels),"brier":float(((full-np.eye(3)[labels])**2).sum(axis=1).mean()),
                             "accepted":int(select.sum()),"harmful":harm,"beneficial":benefit,
                             "baseline_failures":baseline,"final_failures":baseline+harm-benefit})
        print(persistence,lag,flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result",type=Path)
    args = parser.parse_args()
    args.result.parent.mkdir(parents=True,exist_ok=True)
    if args.result.exists():
        raise FileExistsError(args.result)
    table(args.result,run())


if __name__ == "__main__":
    main()
