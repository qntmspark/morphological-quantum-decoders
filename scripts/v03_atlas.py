"""Syndrome-conditioned atlas, matched excitation controls, and v0.2 audit."""

import argparse
import csv
from itertools import product
import json
from pathlib import Path
import tomllib

import numpy as np
from scipy.stats import mannwhitneyu

from mqd.codes import toric_code
from mqd.decoders import DiffusionRule,MatchingDecoder,ResidualMatching
from mqd.dynamics import GrayScott
from mqd.excitation import Excitation
from mqd.recovery import FieldToricDecoder
from mqd.wave import TaggedDecoder


def write_table(path, rows):
    with path.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def audit_gray_scott(base_config):
    cfg=tomllib.loads(base_config.read_text(encoding="utf-8"))
    d,p=cfg["syndrome_distance"],cfg["syndrome_data_p"]
    code=toric_code(d)
    graph=code.x
    noise=np.random.default_rng(cfg["seed"]+2)
    faults=noise.random((cfg["syndrome_shots"],code.qubits))<p
    sources=graph.syndrome(faults)
    reference=MatchingDecoder(graph,np.full(code.qubits,p))
    steps=cfg["syndrome_steps"]
    records=[]
    for feed,kill in product(cfg["feeds"],cfg["kills"]):
        model=GrayScott(feed=feed,kill=kill,steps=steps)
        rule=DiffusionRule(steps=steps)
        decoder=FieldToricDecoder(d,code.toric_edge_orders[0],model,rule)
        occupancy=sources.copy()
        scratch=np.zeros_like(faults)
        decoder._annihilate(occupancy,scratch)
        field=decoder._diffuse(occupancy,rule)
        values=np.stack([np.where(occupancy[:,v],-np.inf,field[:,v]) for v in decoder._neighbors])
        legal=occupancy & (values.max(axis=0)>np.partition(values,-2,axis=0)[-2]+rule.margin)
        rank=np.where(legal,values.argmax(axis=0),-1)
        partial=decoder.decode(sources).corrections
        final=ResidualMatching(graph,decoder,reference).decode(sources).corrections
        logical=graph.observable_parities(final^faults).any(axis=1)
        if not records:
            original=(field,rank,partial,final,logical)
        baseline,initial_rank,initial_local,initial_final,initial_logical=original
        records.append({
            "feed":feed,"kill":kill,"shots":len(faults),"field_rmse":float(np.sqrt(np.mean((field-baseline)**2))),
            "changed_first_proposals":int((rank!=initial_rank).any(axis=1).sum()),
            "changed_local_chains":int((partial!=initial_local).any(axis=1).sum()),
            "changed_final_chains":int((final!=initial_final).any(axis=1).sum()),
            "logical_discordance":int((logical^initial_logical).sum()),"logical_failures":int(logical.sum()),
        })
    return records


def spectral_entropy(field,d):
    power=np.abs(np.fft.fft2(field.reshape(d,d)-field.mean()))**2
    power[0,0]=0
    support=power[power>0]
    if not len(support):
        return 0.
    q=support/support.sum()
    return float(-(q*np.log(q)).sum()/np.log(d*d-1))


def auc(values,ambiguous):
    yes,no=np.asarray(values)[ambiguous],np.asarray(values)[~ambiguous]
    if not len(yes) or not len(no):
        return None
    return float(mannwhitneyu(yes,no).statistic/(len(yes)*len(no)))


def run():
    d,p,n,seed=9,.06,256,934181
    code=toric_code(d)
    graph=code.x
    faults=np.random.default_rng(seed).random((n,code.qubits))<p
    sources=graph.syndrome(faults)
    base=MatchingDecoder(graph,np.full(code.qubits,p))
    mechanism=TaggedDecoder(graph)
    gated=TaggedDecoder(graph,margin=.004)
    records,fields=[],[]
    ambiguous=[]
    density=[]
    for source in sources:
        decisions,fronts=mechanism.decisions(source)
        count=sum(hit.tick>0 and source[target] for arrivals in fronts.values() for target,hit in arrivals.items())
        density.append(count//2)
        ambiguous.append(any(len(x.alternatives)>1 for x in decisions))
    ambiguity_mask=np.array(ambiguous)
    for injection,steps in product((.30,.80,1.30),(6,12,20)):
        modes=[Excitation(label,steps=steps,source=injection) for label in ("linear","nonlinear")]
        u,v=[method.potential(sources,d) for method in modes]
        ungated=[mechanism.decode(sources,field).corrections for field in (u,v)]
        linear,nonlinear=[gated.decode(sources,field).corrections for field in (u,v)]
        remaining=[sources^graph.syndrome(correction) for correction in (linear,nonlinear)]
        finals=[part^base.decode(rest).corrections for part,rest in zip((linear,nonlinear),remaining,strict=True)]
        wrong=[graph.observable_parities(faults^correction).any(axis=1) for correction in finals]
        raw=(ungated[0]!=ungated[1]).any(axis=1)
        gated_change=(linear!=nonlinear).any(axis=1)
        residual_change=(remaining[0]!=remaining[1]).any(axis=1)
        if np.any(raw & (graph.observable_parities(ungated[0]^ungated[1]).any(axis=1))):
            raise RuntimeError("route-only control changed a certified logical cut")
        entropy=np.array([spectral_entropy(row,d) for row in v])
        records.append({
            "source":injection,"steps":steps,"shots":n,"field_rmse":float(np.sqrt(np.mean((u-v)**2))),
            "route_rank_changes":int(raw.sum()),"gated_chain_changes":int(gated_change.sum()),
            "residual_changes":int(residual_change.sum()),"linear_failures":int(wrong[0].sum()),
            "nonlinear_failures":int(wrong[1].sum()),"logical_disagreements":int((wrong[0]^wrong[1]).sum()),
            "ambiguity_cases":int(ambiguity_mask.sum()),"mean_nonlinear_entropy":float(entropy.mean()),
            "entropy_auc_for_ambiguity":auc(entropy,ambiguity_mask),"collision_count_auc_for_ambiguity":auc(
                density,ambiguity_mask),
        })
        options=np.flatnonzero(gated_change|raw)
        i=int(options[0]) if len(options) else int(np.flatnonzero(ambiguity_mask)[0])
        fields.append({"source":injection,"steps":steps,"syndrome":np.flatnonzero(sources[i]).tolist(),
                       "linear":u[i].round(7).tolist(),"nonlinear":v[i].round(7).tolist(),
                       "linear_correction":np.flatnonzero(linear[i]).tolist(),
                       "nonlinear_correction":np.flatnonzero(nonlinear[i]).tolist(),
                       "shot_index":i,"selection":"first changed route or first ambiguous trial"})
    coarse,medium,fine=[
        Excitation("nonlinear",steps=steps,dt=dt).potential(sources,d)
        for steps,dt in ((12,.18),(24,.09),(48,.045))
    ]
    metadata={"distance":d,"data_p":p,"shots":n,"seed":seed,"examples":fields,
              "step_refinement":{"coarse_rms":float(np.sqrt(np.mean((coarse-fine)**2))),
                                 "medium_rms":float(np.sqrt(np.mean((medium-fine)**2)))}}
    return records,metadata


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("v02_config",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    write_table(args.output/"v02_coupling.csv",audit_gray_scott(args.v02_config))
    table,data=run()
    write_table(args.output/"results.csv",table)
    (args.output/"fields.json").write_text(json.dumps(data,separators=(",",":")),encoding="utf-8")
    print(f"Saved {len(table)} paired morphology settings and 25 v0.2 coupling settings")


if __name__=="__main__":
    main()
