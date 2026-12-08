"""Build exact toric and relative-boundary posterior examples and causal witnesses."""

import argparse
from dataclasses import asdict
from itertools import product
import json
from pathlib import Path

import numpy as np

from mqd.ambiguity import HomologyPosterior, affine_ambiguity, bit_labels, incidence
from mqd.codes import planar_code, spacetime_graph, toric_code
from mqd.commitment import compatible_supports, detector_distances, exchange_margin, guard_witness, toric_witness
from mqd.correlated import Generator, ParityNoise
from mqd.decoders import MatchingDecoder
from mqd.envelope import relative_support_certificate
from v04_confidence import table


def matching_labels(graph, probabilities):
    all_syndromes = np.array(list(product((False,True),repeat=graph.nodes)))
    reachable = np.ones(len(all_syndromes),bool)
    if not (graph.edges < 0).any():
        reachable = all_syndromes.sum(axis=1)%2 == 0
    matcher = MatchingDecoder(graph,probabilities)
    chains = matcher.decode(all_syndromes[reachable]).corrections
    assert np.array_equal(all_syndromes[reachable],graph.syndrome(chains))
    labels = np.full(len(all_syndromes),-1,dtype=int)
    labels[bit_labels(all_syndromes[reachable])] = bit_labels(graph.observable_parities(chains))
    return labels


def posterior_examples():
    samples = []
    summaries = []
    for geom, code in (("toric",toric_code(3)),("planar",planar_code(3))):
        graph = code.x
        # Select physical parallel mechanisms, including duplicate latent paths.
        coupled = (Generator((0,1),.17),Generator((0,1),.06),Generator((3,4),.09))
        for cell,shared in (("independent",()),("correlated",coupled)):
            model = ParityNoise(np.full(code.qubits,.055),shared)
            oracle = HomologyPosterior.build(graph,model)
            fallback = matching_labels(graph,model.exact_marginals())
            states = np.flatnonzero(oracle.joint.sum(axis=1)>0)
            row_data = oracle.joint[states]
            fallback_risk = 1-row_data[np.arange(len(states)),fallback[states]].sum()
            oracle_risk = 1-row_data.max(axis=1).sum()
            different = int((np.argmax(row_data,axis=1)!=fallback[states]).sum())
            worse = int((row_data.max(axis=1)-row_data[np.arange(len(states)),fallback[states]]>1e-14).sum())
            summaries.append({"geometry":geom,"model":cell,"syndromes":len(states),"mass":float(row_data.sum()),
                              "matching_failure":float(fallback_risk),"logical_ml_failure":float(oracle_risk),
                              "different_classes":different,"strictly_suboptimal_matching":worse})
            edge=1 if geom=="planar" else 0
            chosen = np.arange(code.qubits)==edge
            source = graph.syndrome(chosen)
            alternative = np.isin(np.arange(code.qubits),[0,2] if geom=="planar" else [1,2])
            assert np.array_equal(source,graph.syndrome(alternative))
            sites = [int(x) for x in graph.edges[edge] if x>=0]
            active_mask = np.isin(np.arange(graph.nodes),sites)
            for footprint, observed in (("local",active_mask),("full",np.ones(graph.nodes,bool))):
                ids = np.flatnonzero(observed)
                local = HomologyPosterior.build(graph,model,ids)
                norm = local.distribution(source[ids])
                summary = asdict(affine_ambiguity(incidence(graph)[ids],graph.observables))
                reference_label = int(bit_labels(graph.observable_parities(chosen)))
                norm = norm[np.arange(len(norm))^reference_label]
                record = {"name":geom+"_"+cell+"_"+footprint,"geometry":geom,"noise":cell,"footprint":footprint,
                          "sites":ids.tolist(),"observation":np.flatnonzero(source & observed).tolist(),
                          "class_mass":norm.tolist(),"reference_chain":np.flatnonzero(chosen).tolist(),
                          "alternative":np.flatnonzero(alternative).tolist(),**summary}
                for key,action in (("commit",chosen),("alternative_commit",alternative)):
                    risk = oracle.commitment_risk(graph,fallback,action,observed,source)
                    record[key] = {**asdict(risk),"excess":risk.excess}
                samples.append(record)
    return summaries,samples


def build_witnesses():
    witnesses = []
    rows = []
    for d in (5,7,9,11,13,15):
        for radius in range((d-1)//2):
            record = toric_witness(d,radius)
            a,b = record["cases"]
            assert a["observed"] == b["observed"] == [0]
            assert a["best_uses_mark"] is not b["best_uses_mark"]
            if d == 2*radius+3:
                assert a["forced_logicals"] == b["forced_logicals"] == [1,0]
            witnesses.append(record)
            rows.append({"distance":d,"radius":radius,"local_depth":radius,"weight":radius+1,
                         "opposite_completion_cost":a["opposite_cost"],
                         "logical_when_frozen_wrong":int(all(any(x["forced_logicals"]) for x in (a,b))),
                         "minimum_cost_ambiguity":1})
    graph = planar_code(5).x
    parts = [set(range(2)),set(range(2,5))]
    certificate = {"distance":5,"edges":graph.edges.tolist(),"supports":[sorted(s) for s in parts],
                   "individual":[relative_support_certificate(graph,s) for s in parts],
                   "union":compatible_supports(graph,parts)}
    assert certificate["individual"] == [True,True] and not certificate["union"]

    geo = toric_code(7).x
    spacetime = spacetime_graph(geo,3)
    witness = toric_witness(7,2)
    prefix = np.isin(np.arange(spacetime.nodes)%geo.nodes,witness["visible"])
    video = []
    for row in witness["cases"]:
        chain = np.isin(np.arange(len(spacetime.edges)),row["fault"])
        syndrome = spacetime.syndrome(chain)
        video.append({"fault":row["fault"],"observed":np.flatnonzero(syndrome & prefix).tolist(),
                      "exterior":np.flatnonzero(syndrome & ~prefix).tolist()})
    assert video[0]["observed"] == video[1]["observed"]
    return rows,{"toric":witnesses,"planar":certificate,"spacetime":{"distance":7,"slices":4,
                 "visible":witness["visible"],"cases":video}}


def exchange_atlas():
    for d in range(3,20,2):
        graph = toric_code(d).x
        metric = detector_distances(graph,np.ones(len(graph.edges)))
        u,v = graph.edges[0]
        for radius in range(1,10):
            outside = np.flatnonzero(np.minimum(metric[u],metric[v]) > radius)
            margin = exchange_margin(metric,u,v,outside)
            yield {"distance":d,"radius":radius,"guard_sites":graph.nodes-len(outside),
                   "fraction_observed":1-len(outside)/graph.nodes,"exterior_sites":len(outside),
                   "margin":margin if np.isfinite(margin) else "","guarantees_minimum_cost":int(margin>=0),
                   "requires_pair_in_all_minima":int(margin>0)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args = parser.parse_args()
    args.destination.mkdir(parents=True,exist_ok=False)
    target = args.destination
    summary,examples = posterior_examples()
    atlas,structures = build_witnesses()
    table(target/"oracle.csv",summary)
    table(target/"locality.csv",atlas)
    table(target/"exchange_atlas.csv",list(exchange_atlas()))
    guard = [guard_witness(d) for d in range(3,20,2)]
    (target/"guard-witnesses.json").write_text(json.dumps(guard,indent=2)+"\n",encoding="utf-8")
    for name,data in (("posterior",examples),("witnesses",structures)):
        (target/(name+".json")).write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
