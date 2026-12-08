"""Frozen paired confidence study on controlled correlated toric X noise."""

import argparse
from dataclasses import dataclass
import csv
import json
from pathlib import Path
from time import perf_counter_ns
import tomllib

import numpy as np
from scipy.stats import binomtest

from mqd.codes import toric_code
from mqd.confidence import (BinaryScore, PatchPosterior, calibration_feature, commit_edges,
                            field_features, geometric_features, isolated_edge_candidates,
                            patches, pathway_fields)
from mqd.correlated import GeneratorMatching, controlled_strings, hotspot_marginals
from mqd.decoders import MatchingDecoder
from mqd.experiment import wilson
from v03_holdout import paired_interval

FEATURES=("geometry","linear","nonlinear")


@dataclass
class Dataset:
    source: np.ndarray
    faults: np.ndarray
    row: np.ndarray
    edge: np.ndarray
    context: np.ndarray
    x: dict
    label: np.ndarray


def noise_model(cell, code, share):
    p=cell["data_p"]
    target=hotspot_marginals(code.distance,p,cell["hotspot_phase"]) if "hotspot_phase" in cell else np.full(code.qubits,p)
    model=controlled_strings(code,target,length=cell["length"],share=share)
    np.testing.assert_allclose(model.exact_marginals(),target,atol=2e-15)
    return model,target


def sample(cell,cfg,seed,shots):
    code=toric_code(cell["distance"])
    graph=code.x
    model,target=noise_model(cell,code,cfg["shared_fraction"])
    label_id=sum(ord(c) for c in cell["name"])
    rng=np.random.default_rng([seed,code.distance,label_id])
    faults=model.sample(rng,shots)
    source=graph.syndrome(faults)
    row,edge=isolated_edge_candidates(graph,source)
    context=patches(code.distance,source,row,edge)
    geometry=geometric_features(context,edge>=code.distance**2,target[edge])
    predictors={"geometry":geometry}
    for name in ("linear","nonlinear"):
        fields=field_features(context,nonlinear=name=="nonlinear",steps=cfg["source_steps"],dt=cfg["dt"])
        predictors[name]=np.column_stack([geometry,fields])
    return Dataset(source,faults,row,edge,context,predictors,faults[row,edge])


def train(cfg):
    groups={}
    for role,seed,shots in (("fit",cfg["fit_seed"],cfg["fit_shots_per_cell"]),
                            ("calibration",cfg["calibration_seed"],cfg["calibration_shots_per_cell"])):
        groups[role]=[sample(cell,cfg,seed,shots) for cell in cfg["cells"]]
    labels=np.concatenate([data.label for data in groups["fit"]])
    validation=np.concatenate([data.label for data in groups["calibration"]])
    fit={}
    for name in FEATURES:
        model=BinaryScore.train(np.concatenate([data.x[name] for data in groups["fit"]]),labels)
        heldout=model.predict(np.concatenate([data.x[name] for data in groups["calibration"]]))
        calibration=BinaryScore.train(calibration_feature(heldout),validation)
        fit[name]=(model,calibration)
    return fit,float(labels.mean()),groups["calibration"]


def predict(fit,name,data):
    model,calibrator=fit[name]
    return calibrator.predict(calibration_feature(model.predict(data.x[name])))


def exact_probabilities(graph,model,data,tables):
    p=np.empty(len(data.edge))
    for edge in np.unique(data.edge):
        chosen=data.edge==edge
        if edge not in tables:
            tables[edge]=PatchPosterior.build(graph,model,int(edge))
        p[chosen]=tables[edge].infer(data.source[data.row[chosen]])
    if not np.isfinite(p).all():
        raise RuntimeError("observed syndrome has zero probability under the exact toy model")
    return p


def reliability(p, y):
    ids=np.minimum((10*p).astype(int),9)
    rows=[]
    for k in range(10):
        slice_=ids==k
        if slice_.any():
            rows.append({"bin_low":k/10,"bin_high":(k+1)/10,"count":int(slice_.sum()),
                         "mean_probability":float(p[slice_].mean()),"edge_frequency":float(y[slice_].mean())})
    return rows


def br_interval(other, ref, target, shot_indices, shots, seed):
    delta=(other-target)**2-(ref-target)**2
    rates=np.bincount(shot_indices,weights=delta,minlength=shots)
    mass=np.bincount(shot_indices,minlength=shots)
    rng=np.random.default_rng(seed)
    selection=rng.integers(0,shots,size=(400,shots))
    value=rates[selection].sum(axis=1)/mass[selection].sum(axis=1)
    return tuple(np.quantile(value,[.025,.975]))


def outcomes(graph, data, posterior, gate, solver, true_logical, verify=False):
    chosen=posterior >= gate
    chain=commit_edges(graph,data.row,data.edge,chosen,len(data.source))
    remaining=data.source ^ graph.syndrome(chain)
    prediction=graph.observable_parities(chain)
    used=remaining.any(axis=1)
    if used.any():
        tail=solver.predict(remaining[used])
        if verify:
            solver.verify(remaining[used],tail)
        prediction[used] ^= tail
    return (prediction!=true_logical).any(axis=1), chosen, used, int(remaining.sum())


def run_cell(cell,cfg,seed,fit,constant,tables):
    n=cfg["primary_shots_per_seed"] if cell["name"]==cfg["primary_cell"] else cfg["exploratory_shots_per_seed"]
    code=toric_code(cell["distance"])
    graph=code.x
    model,target=noise_model(cell,code,cfg["shared_fraction"])
    data=sample(cell,cfg,seed,n)
    true=graph.observable_parities(data.faults)
    start=perf_counter_ns()
    latent=GeneratorMatching(graph,model)
    latent_prediction=latent.predict(data.source)
    reference=(latent_prediction!=true).any(axis=1)
    known_wall=(perf_counter_ns()-start)/1e6
    latent.verify(data.source,latent_prediction)
    marginal=MatchingDecoder(graph,target)
    marginal_chain=marginal.decode(data.source).corrections
    uniform=MatchingDecoder(graph,np.full(code.qubits,cell["data_p"]))
    uniform_chain=uniform.decode(data.source).corrections
    for chain in (marginal_chain,uniform_chain):
        if np.any(graph.syndrome(chain)^data.source):
            raise RuntimeError("matching output left measured defects")
    marginal_fail=(graph.observable_parities(marginal_chain)!=true).any(axis=1)
    uninformed=(graph.observable_parities(uniform_chain)!=true).any(axis=1)
    scores={name:predict(fit,name,data) for name in FEATURES}
    scores["patch_posterior"]=exact_probabilities(graph,model,data,tables)
    scores["constant"]=np.full(len(data.edge),constant)
    rows,risks,bins,summary=[],[],[],[]
    names={"generator_mwpm":reference,"marginal_mwpm":marginal_fail,"uniform_mwpm":uninformed}
    components={}
    for name,score in scores.items():
        records=reliability(score,data.label)
        bins.extend({"cell":cell["name"],"seed":seed,"method":name,**record} for record in records)
        lo,hi=br_interval(score,scores["linear"],data.label,data.row,n,seed)
        summary.append({
            "cell":cell["name"],"seed":seed,"method":name,"candidates":len(score),
            "brier":float(np.mean((score-data.label)**2)),
            "ece":sum(abs(b["mean_probability"]-b["edge_frequency"])*b["count"] for b in records)/len(score),
            "brier_delta_vs_linear_low":lo,"brier_delta_vs_linear_high":hi,
        })
        if name=="constant":
            continue
        for threshold in cfg["coverage_thresholds"]:
            failed,keep,used,remaining=outcomes(
                graph,data,score,threshold,latent,true,verify=threshold==cfg["commit_threshold"]
            )
            selected=int(keep.sum())
            risks.append({
                "cell":cell["name"],"seed":seed,"method":name,"threshold":threshold,"shots":n,
                "candidates":len(keep),"accepted":selected,"accepted_wrong_edges":int((keep&~data.label).sum()),
                "coverage":selected/len(keep),"selective_edge_risk":int((keep&~data.label).sum())/selected if selected else "",
                "logical_failures":int(failed.sum()),"fallback_shots":int(used.sum()),"fallback_detectors":remaining,
            })
            if threshold==cfg["commit_threshold"]:
                names[name]=failed
                components[name]=(selected,int(used.sum()),remaining)
    for name,failed in names.items():
        a,b=int((failed&~reference).sum()),int((reference&~failed).sum())
        x,y=wilson(int(failed.sum()),n)
        selected,used,remaining=components.get(name,(0,int(data.source.any(axis=1).sum()),int(data.source.sum())))
        rows.append({
            "cell":cell["name"],"distance":cell["distance"],"data_p":cell["data_p"],
            "realized_p":float(data.faults.mean()),"seed":seed,"shots":n,"decoder":name,
            "logical_failures":int(failed.sum()),"wilson_low":x,"wilson_high":y,
            "candidate_only_vs_generator":a,"generator_only":b,
            "accepted_edges":selected,"fallback_shots":used,"detectors_to_matching":remaining,
            "input_detectors":int(data.source.sum()),"invalid_output":0,
        })
    a,b=names["nonlinear"],names["linear"]
    detail={"cell":cell["name"],"seed":seed,"shots":n,"nonlinear_only":int((a&~b).sum()),
            "linear_only":int((b&~a).sum()),"generator_construct_decode_ms":known_wall}
    return rows,risks,bins,summary,detail


def preview(fit,validation,cfg):
    source=validation[2]
    geometry=source.x["geometry"]
    scores={name:predict(fit,name,source) for name in FEATURES}
    examples=[]
    groups=[np.argsort(scores["nonlinear"])[len(source.edge)//3],
            np.argmax(np.abs(scores["nonlinear"]-scores["linear"])),
            np.argmax(np.abs(scores["nonlinear"]-scores["geometry"]))]
    for index in groups:
        i=int(index)
        patch=source.context[i:i+1]
        frames={}
        for name in ("linear","nonlinear"):
            frames[name]=[pathway_fields(patch,nonlinear=name=="nonlinear",steps=t,dt=cfg["dt"])[0]
                          .round(6).tolist() for t in (1,3,6,9,12)]
        examples.append({"syndrome":patch[0].astype(int).tolist(),"scores":{k:float(v[i]) for k,v in scores.items()},
                         "ticks":[1,3,6,9,12],"fields":frames,"geometry":geometry[i].tolist()})
    return {"examples":examples,"source":"independent calibration split, three illustrative candidate patches"}


def table(path,rows):
    with path.open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config",type=Path)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    cfg=tomllib.loads(args.config.read_text(encoding="utf-8"))
    args.destination.mkdir(parents=True,exist_ok=False)
    fit,constant,validation=train(cfg)
    tables={key:[] for key in ("results","coverage","reliability","brier","discordances")}
    for cell in cfg["cells"]:
        posterior_tables={}
        for seed in cfg["holdout_seeds"]:
            outputs=run_cell(cell,cfg,seed,fit,constant,posterior_tables)
            for name,output in zip(tables,outputs,strict=True):
                tables[name].extend(output if isinstance(output,list) else [output])
            print(cell["name"],seed,flush=True)
    chosen=[r for r in tables["discordances"] if r["cell"]==cfg["primary_cell"]]
    a,b,n=[sum(r[key] for r in chosen) for key in ("nonlinear_only","linear_only","shots")]
    summary={"shots":n,"nonlinear_only":a,"linear_only":b,"difference":(a-b)/n,
             "interval":paired_interval(a,b,n),"exact_mcnemar_p":binomtest(a,a+b,.5).pvalue if a+b else 1.}
    for name,rows in tables.items():
        table(args.destination/(name+".csv"),rows)
    (args.destination/"primary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    (args.destination/"examples.json").write_text(json.dumps(preview(fit,validation,cfg),separators=(",",":")),encoding="utf-8")
    (args.destination/"config.toml").write_bytes(args.config.read_bytes())


if __name__=="__main__":
    main()
