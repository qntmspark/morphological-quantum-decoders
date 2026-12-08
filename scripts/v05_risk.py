"""Frozen paired test of logical harm and benefit from one local proposal."""

import argparse
from dataclasses import dataclass
from functools import lru_cache
import json
from pathlib import Path
from time import perf_counter_ns
import tomllib

import numpy as np

from mqd.codes import toric_code
from mqd.commitment import ExchangeGuard, logical_counterfactual
from mqd.confidence import (BinaryScore, calibration_feature, field_features, geometric_features,
                            isolated_edge_candidates, patch_belief_propagation, patches)
from mqd.correlated import Generator, GeneratorMatching, ParityNoise, controlled_strings, hotspot_marginals
from v03_holdout import paired_interval
from v04_beliefs import pairing_margin
from v04_confidence import table

LEARNED = ("geometry", "linear", "nonlinear", "belief")


@dataclass(frozen=True)
class Group:
    labels: np.ndarray
    direct_failure: np.ndarray
    shot: np.ndarray
    detectors: np.ndarray
    features: dict
    certified: dict
    edge_truth: np.ndarray


def burst_noise(code, p):
    d = code.distance
    support = []
    for y in range(d):
        for x in range(d):
            east = (x+1) % d
            south = (y+1) % d
            support.append((y*d+x, d*d+y*d+east, south*d+east))
            support.append((d*d+y*d+x, south*d+x, d*d+south*d+east))
    mechanisms = tuple(Generator(edge, .085*p) for edge in support)
    shared = ParityNoise(np.zeros(code.qubits),mechanisms)
    prior = shared.exact_marginals()
    model = ParityNoise((p-prior)/(1-2*prior),mechanisms)
    np.testing.assert_allclose(model.exact_marginals(),p,atol=2e-15)
    return model


def model_for(cell, code, phase=0):
    if cell["name"] == "bursts":
        return burst_noise(code,cell["p"])
    p = cell["p"]
    if cell["name"] == "drifting_hotspot":
        p = hotspot_marginals(code.distance,p,phase,spread=1.3)
    model = controlled_strings(code,p,length=cell["length"],share=.65)
    np.testing.assert_allclose(model.exact_marginals(),p,atol=2e-15)
    return model


@lru_cache(maxsize=4)
def guards(distance, radii):
    graph = toric_code(distance).x
    return {r: ExchangeGuard.build(graph,np.ones(len(graph.edges)),r) for r in radii}


def proposal(graph, source, priority):
    shots, edges = isolated_edge_candidates(graph,source)
    order = np.lexsort((priority[edges],shots))
    shots,edges = shots[order],edges[order]
    unique = np.concatenate(([True],shots[1:] != shots[:-1])) if len(shots) else np.empty(0,dtype=bool)
    return shots[unique],edges[unique]


def geometry_inputs(patch, edge, code, p):
    y,x = np.indices((7,7))
    distance = np.abs(y-3) + np.minimum(np.abs(x-3),np.abs(x-4))
    shell = np.array([np.min(distance[current & (distance > 0)],initial=8) for current in patch])
    base = geometric_features(patch,edge>=code.distance**2,np.full(len(edge),p))
    return np.column_stack([base,pairing_margin(patch),shell])


def belief_scores(graph, model, edge, source):
    scores = np.empty(len(edge))
    for e in np.unique(edge):
        mouse = edge == e
        local, inverse = np.unique(source[mouse],axis=0,return_inverse=True)
        value = patch_belief_propagation(graph,model,int(e),local)
        scores[mouse] = value[inverse]
    return scores


def inputs(code, source, shot, edge, model, p, cfg, methods):
    patch = patches(code.distance,source,shot,edge)
    base = geometry_inputs(patch,edge,code,p)
    sets = {"geometry":base}
    for method in ("linear","nonlinear"):
        if method in methods:
            field = field_features(patch,nonlinear=method=="nonlinear",
                                  steps=cfg["field_steps"],dt=cfg["field_dt"])
            sets[method] = np.column_stack([base,field])
    if "belief" in methods:
        belief = belief_scores(code.x,model,edge,source[shot])
        sets["belief"] = np.column_stack([base,belief])
    return sets


def evaluate_block(cell, cfg, seed, count, phase, methods):
    code = toric_code(cfg["distance"])
    graph = code.x
    model = model_for(cell,code,phase)
    rng = np.random.default_rng([seed,sum(map(ord,cell["name"])),phase])
    priority = rng.permutation(code.qubits)
    faults = model.sample(rng,count)
    source = graph.syndrome(faults)
    truth = graph.observable_parities(faults)

    # The decoder-facing features have no physical-error labels.
    shot,edge = proposal(graph,source,priority)
    selected = source[shot]
    features = inputs(code,source,shot,edge,model,cell["p"],cfg,methods)
    accepted = {r: policy.accepts(selected,edge) for r,policy in guards(code.distance,tuple(cfg["guards"])).items()}
    solver = GeneratorMatching(graph,model)
    direct = solver.predict(source)
    remaining = selected.copy()
    remaining[np.arange(len(shot))[:, None],graph.edges[edge]] ^= True
    tail = solver.predict(remaining)
    solver.verify(source[:min(64,len(source))],direct[:64])
    if len(remaining):
        solver.verify(remaining[:64],tail[:64])
    committed = tail ^ graph.observables.T[edge]
    labels = logical_counterfactual(truth[shot],direct[shot],committed)
    return Group(labels,(direct!=truth).any(axis=1),shot,source.sum(axis=1),features,accepted,faults[shot,edge])


def sample(cell, cfg, seed, count, methods=LEARNED):
    if cell["name"] != "drifting_hotspot":
        return evaluate_block(cell,cfg,seed,count,0,methods)
    blocks = [evaluate_block(cell,cfg,seed,count//4,phase,methods) for phase in (0,2,4,6)]
    indices = np.concatenate([block.shot+i*(count//4) for i,block in enumerate(blocks)])
    return Group(np.concatenate([b.labels for b in blocks]),np.concatenate([b.direct_failure for b in blocks]),
                 indices,np.concatenate([b.detectors for b in blocks]),
                 {k:np.concatenate([b.features[k] for b in blocks]) for k in methods},
                 {k:np.concatenate([b.certified[k] for b in blocks]) for k in cfg["guards"]},
                 np.concatenate([b.edge_truth for b in blocks]))


def fit_scores(training, calibration):
    train_labels = np.concatenate([g.labels for g in training])
    cal_labels = np.concatenate([g.labels for g in calibration])
    fit = {}
    for method in training[0].features:
        train = np.concatenate([g.features[method] for g in training])
        valid = np.concatenate([g.features[method] for g in calibration])
        classifiers = []
        for label in (1,2):
            model = BinaryScore.train(train,train_labels==label)
            scale = BinaryScore.train(calibration_feature(model.predict(valid)),cal_labels==label)
            classifiers.append((model,scale))
        fit[method] = classifiers
    return fit


def probabilities(fit, method, values):
    predicted = np.column_stack([calibrator.predict(calibration_feature(model.predict(values)))
                                 for model,calibrator in fit[method]])
    predicted /= np.maximum(1,predicted.sum(axis=1,keepdims=True))
    return np.column_stack([1-predicted.sum(axis=1),predicted])


def score_probabilities(fit, group):
    return {method:probabilities(fit,method,group.features[method]) for method in LEARNED}


def selected_at(prob, cutoff):
    return prob[:,1]-prob[:,2] <= cutoff


def selector_on_calibration(group, predictions, cutoffs, budget):
    difference = (group.labels==1).astype(int) - (group.labels==2)
    return {method:max([cutoff for cutoff in cutoffs
                        if difference[selected_at(prob,cutoff)].sum()/len(group.detectors) <= budget],default=-1.)
            for method,prob in predictions.items()}

def policy_row(group, keep, cell, seed, method, cutoff, kind):
    n = len(group.detectors)
    chosen = group.shot[keep]
    harm = int((keep & (group.labels==1)).sum())
    benefit = int((keep & (group.labels==2)).sum())
    lo,hi = paired_interval(harm,benefit,n)
    return {"cell":cell,"seed":seed,"method":method,"kind":kind,"cutoff":cutoff,"shots":n,
            "proposals":len(group.shot),"accepted":len(chosen),
            "fallback_shots":int((group.detectors>0).sum()-(group.detectors[chosen]==2).sum()),
            "input_detectors":int(group.detectors.sum()),"endpoints_removed":2*len(chosen),
            "harmful":harm,"beneficial":benefit,"direct_failures":int(group.direct_failure.sum()),
            "failures":int(group.direct_failure.sum())+harm-benefit,"paired_low":lo,"paired_high":hi}


def reliability_rows(cell,seed,method,labels,pred):
    answer = []
    for j,name in ((1,"harmful"),(2,"beneficial")):
        bin_id = np.minimum((pred[:,j]*10).astype(int),9)
        for k in np.unique(bin_id):
            use = bin_id == k
            answer.append({"cell":cell,"seed":seed,"method":method,"outcome":name,"bin":int(k),
                           "count":int(use.sum()),"forecast":float(pred[use,j].mean()),
                           "frequency":float((labels[use]==j).mean())})
    return answer


def paired_bootstrap(blocks, draws):
    rng = np.random.default_rng(550289)
    output = []
    n = sum(len(block) for block in blocks)
    for start in range(0,draws,32):
        batch = min(32,draws-start)
        means = np.zeros(batch)
        for block in blocks:
            indices = rng.integers(0,len(block),size=(batch,len(block)))
            means += block[indices].sum(axis=1)
        output.extend(means/n)
    return [float(x) for x in np.quantile(output,[.025,.975])]


def collect(cfg, destination):
    training = [sample(cell,cfg,cfg["training_seed"],cfg["training_per_cell"]) for cell in cfg["cells"]]
    calibration = [sample(cell,cfg,cfg["calibration_seed"],cfg["calibration_per_cell"]) for cell in cfg["cells"]]
    fit = fit_scores(training,calibration)
    policies, losses, reliability, edge_audit, thresholds, primary = [],[],[],[],[],[]
    for cell,valid in zip(cfg["cells"],calibration,strict=True):
        name = cell["name"]
        options = selector_on_calibration(valid,score_probabilities(fit,valid),cfg["score_cutoffs"],cfg["risk_budget"])
        for method,cutoff in options.items():
            prediction = probabilities(fit,method,valid.features[method])
            thresholds.append(policy_row(valid,selected_at(prediction,cutoff),name,cfg["calibration_seed"],
                                         method,cutoff,"calibration"))
        for seed in cfg["holdout_seeds"]:
            n = cfg["holdout_primary_per_seed"] if name == cfg["primary"] else cfg["holdout_other_per_seed"]
            block = sample(cell,cfg,seed,n)
            learned = score_probabilities(fit,block)
            true = np.eye(3)[block.labels]
            block_losses = {}
            for method,prediction in learned.items():
                loss = np.square(prediction-true).sum(axis=1)
                block_losses[method] = loss
                losses.append({"cell":name,"seed":seed,"method":method,"proposals":len(loss),
                               "brier":float(loss.mean()),"actual_harm":float((block.labels==1).mean()),
                               "actual_benefit":float((block.labels==2).mean())})
                reliability.extend(reliability_rows(name,seed,method,block.labels,prediction))
                for cutoff in cfg["score_cutoffs"]:
                    policies.append(policy_row(block,selected_at(prediction,cutoff),name,seed,method,cutoff,"grid"))
                cutoff = options[method]
                policies.append(policy_row(block,selected_at(prediction,cutoff),name,seed,method,cutoff,"fixed_budget"))
            for radius,selected in block.certified.items():
                policies.append(policy_row(block,selected,name,seed,"exchange",radius,"guard"))
            policies.append(policy_row(block,np.ones(len(block.shot),bool),name,seed,"adjacent","","baseline"))
            policies.append(policy_row(block,np.zeros(len(block.shot),bool),name,seed,"direct","","baseline"))
            for value in (False,True):
                subset = block.edge_truth == value
                edge_audit.append({"cell":name,"seed":seed,"edge_flipped":int(value),"proposals":int(subset.sum()),
                                   "harmful":int((subset & (block.labels==1)).sum()),
                                   "beneficial":int((subset & (block.labels==2)).sum())})
            if name == cfg["primary"]:
                primary.append(block_losses["nonlinear"]-block_losses["linear"])
            print(name,seed,len(block.shot),flush=True)
    for name,rows in (("risk",policies),("scores",losses),("reliability",reliability),
                      ("edge_audit",edge_audit),("calibration",thresholds)):
        table(destination/(name+".csv"),rows)
    summary = {"cell":cfg["primary"],"physical_shots":len(primary)*cfg["holdout_primary_per_seed"],
               "proposals":sum(map(len,primary)),"difference":float(np.concatenate(primary).mean()),
               "interval":paired_bootstrap(primary,cfg["bootstrap_draws"]),
               "practical_reduction":cfg["brier_meaningful"],"calibration_logical_budget":cfg["risk_budget"]}
    (destination/"primary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    return fit


def profile(cfg, fit, output):
    """Time feature processing and residual matching on common warmed batches."""
    code = toric_code(cfg["distance"])
    graph = code.x
    cell = next(cell for cell in cfg["cells"] if cell["name"] == cfg["primary"])
    noise = model_for(cell,code)
    solver = GeneratorMatching(graph,noise)
    rng = np.random.default_rng(550302)
    priority = rng.permutation(code.qubits)
    batch_count,batch_size = 8,128
    prepared = [graph.syndrome(noise.sample(rng,batch_size)) for _ in range(batch_count)]
    all_rows = []
    for method in ("direct",*LEARNED):
        samples = {cutoff:[] for cutoff in (cfg["score_cutoffs"] if method!="direct" else ["None"])}
        for index,source in enumerate([prepared[0],*prepared]):
            start = perf_counter_ns()
            if method != "direct":
                shot,edge = proposal(graph,source,priority)
                data = inputs(code,source,shot,edge,noise,cell["p"],cfg,(method,))
                scores = probabilities(fit,method,data[method])
            features = (perf_counter_ns()-start)/1000
            for cutoff,data in samples.items():
                start = perf_counter_ns()
                if method != "direct":
                    selected = selected_at(scores,cutoff)
                    rows,edges = shot[selected],edge[selected]
                    remaining = source.copy()
                    remaining[rows[:,None],graph.edges[edges]] ^= True
                    prediction = np.zeros((len(source),len(graph.observables)),bool)
                    prediction[rows] ^= graph.observables.T[edges]
                else:
                    remaining = source
                    prediction = np.zeros((len(source),len(graph.observables)),bool)
                active = remaining.any(axis=1)
                prediction[active] ^= solver.predict(remaining[active])
                solve = (perf_counter_ns()-start)/1000
                if index:
                    data.append((features,solve,int(remaining.sum())))
        for cutoff,data in samples.items():
            values = np.array(data)
            seconds = values[:,:2].sum(axis=1)
            all_rows.append({"method":method,"cutoff":cutoff,"batch_size":batch_size,"batches":len(values),
                             "median_feature_us":float(np.median(values[:,0])),"median_fallback_us":float(np.median(values[:,1])),
                             "median_total_us":float(np.median(seconds)),"p95_total_us":float(np.quantile(seconds,.95)),
                             "matching_endpoints":int(values[:,2].sum())})
    table(output,all_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--profile",action="store_true")
    args = parser.parse_args()
    cfg = tomllib.loads(args.config.read_text(encoding="utf-8"))
    args.destination.mkdir(parents=True,exist_ok=False)
    (args.destination/"config.toml").write_bytes(args.config.read_bytes())
    fit = collect(cfg,args.destination)
    if args.profile:
        profile(cfg,fit,args.destination/"profile.csv")


if __name__ == "__main__":
    main()
