"""Exact fault-order tables with geometric classification of leading failures."""

import argparse
from collections import Counter
from itertools import product
from pathlib import Path
from math import comb

import numpy as np

from mqd.ambiguity import bit_labels
from mqd.codes import toric_code
from mqd.commitment import ExchangeGuard
from mqd.correlated import GeneratorMatching,controlled_strings
from mqd.decoders import MatchingDecoder,ResidualMatching
from mqd.fast_wave import FastToricTagged
from v03_exact import weight_examples
from v04_confidence import table
from v05_risk import proposal


def canon_maps(graph,d):
    lookup = {tuple(sorted(edge)): i for i,edge in enumerate(graph.edges)}
    sites = np.arange(graph.nodes)
    y,x = divmod(sites,d)
    maps = []
    for swap,sx,sy,dx,dy in product((False,True),(-1,1),(-1,1),range(d),range(d)):
        a,b = (y,x) if swap else (x,y)
        transform = ((sy*b+dy) % d)*d + ((sx*a+dx) % d)
        maps.append([lookup[tuple(sorted(edge))] for edge in transform[graph.edges]])
    return np.array(maps)


def canonical(maps,case):
    return min(map(tuple,np.sort(maps[:,case],axis=1)))


def state(graph,matcher,source,shot,edge):
    burned = source[shot].copy()
    burned[np.arange(len(shot))[:,None],graph.edges[edge]] ^= True
    part = matcher(burned)
    return part ^ graph.observables.T[edge]


def independent(distance, max_weight):
    code = toric_code(distance)
    graph = code.x
    matching = MatchingDecoder(graph,np.full(code.qubits,.055))
    tagged = ResidualMatching(graph,FastToricTagged(code),matching)
    guards = {r:ExchangeGuard.build(graph,np.ones(code.qubits),r) for r in (1,2,3,4)}
    policies = ["matching","tagged","adjacent_ascending","adjacent_descending",*[f"exchange_{r}" for r in guards]]
    maps = canon_maps(graph,distance)
    results,orbits,measured = [],[],set()
    for weight in range(max_weight+1):
        counts = {name:Counter() for name in policies}
        local_cases = {name:[] for name in policies if name not in measured}
        for cases,error in weight_examples(code.qubits,weight,chunk=2048):
            source = graph.syndrome(error)
            truth = graph.observable_parities(error)
            direct = matching.decode(source).corrections
            base = graph.observable_parities(direct)
            tail = lambda s: graph.observable_parities(matching.decode(s).corrections)
            chosen = tagged.decode(source).corrections
            assert not (graph.syndrome(chosen)^source).any()
            predictions = {"matching":base,"tagged":graph.observable_parities(chosen)}
            for name,priority in (("adjacent_ascending",np.arange(code.qubits)),
                                  ("adjacent_descending",-np.arange(code.qubits))):
                shot,edge = proposal(graph,source,priority)
                updated = state(graph,tail,source,shot,edge)
                predictions[name] = base.copy()
                predictions[name][shot] = updated
                if name == "adjacent_ascending":
                    for radius,guard in guards.items():
                        selected = guard.accepts(source[shot],edge)
                        name_guard = f"exchange_{radius}"
                        predictions[name_guard] = base.copy()
                        predictions[name_guard][shot[selected]] = updated[selected]
            for policy,recovery in predictions.items():
                masks = bit_labels(recovery^truth)
                counts[policy].update(masks.tolist())
                if policy in local_cases:
                    local_cases[policy].extend((cases[i],int(masks[i])) for i in np.flatnonzero(masks))
        for name in policies:
            histogram = counts[name]
            row = {"distance":distance,"order":weight,"policy":name,"shots":sum(histogram.values()),
                   "failures":sum(histogram[label] for label in (1,2,3)),
                   "logical_x":histogram[1],"logical_y":histogram[2],"logical_both":histogram[3]}
            assert row["shots"] == comb(code.qubits,weight)
            results.append(row)
            if name in local_cases and row["failures"]:
                measured.add(name)
                by_orbit = Counter((canonical(maps,case),sig) for case,sig in local_cases[name])
                for (case,sig),count in sorted(by_orbit.items()):
                    orbits.append({"distance":distance,"order":weight,"policy":name,
                                   "orbit_representative":" ".join(map(str,case)),"logical_signature":sig,"count":count})
    return results,orbits


def first_matching_order(d):
    code = toric_code(d)
    graph = code.x
    weight = (d+1)//2
    matcher = MatchingDecoder(graph,np.full(code.qubits,.055))
    line_faults = []
    for axis in (0,1):
        for origin in range(d):
            line = [origin*d+x for x in range(d)] if not axis else [d*d+x*d+origin for x in range(d)]
            for fault_ids,_ in weight_examples(d,weight):
                line_faults.extend([line[i] for i in part] for part in fault_ids)
    error = np.zeros((len(line_faults),code.qubits),dtype=bool)
    error[np.arange(len(error))[:,None],np.array(line_faults)] = True
    chain = matcher.decode(graph.syndrome(error)).corrections
    failures = graph.observable_parities(error^chain).any(axis=1)
    assert failures.all()
    return {"distance":d,"minimum_failing_order":weight,"leading_coefficient":int(failures.sum()),
            "exact_by_straight_winding_theorem":1}


def latent_orders(distance):
    code = toric_code(distance)
    graph = code.x
    noise = controlled_strings(code,.055,length=3,share=.65)
    mechanisms = noise.generators
    transform = np.zeros((len(mechanisms),code.qubits),dtype=np.uint8)
    for i,event in enumerate(mechanisms):
        transform[i,list(event.edges)] = 1
    oracle = GeneratorMatching(graph,noise)
    marginal = MatchingDecoder(graph,noise.exact_marginals())
    result = []
    for weight in range(3):
        counts = Counter()
        masses = Counter()
        for events,mask in weight_examples(len(mechanisms),weight,chunk=2048):
            physical = ((mask.astype(np.uint8) @ transform) & 1).astype(bool)
            source, truth = graph.syndrome(physical),graph.observable_parities(physical)
            predictions = {"generator_mwpm":oracle.predict(source),
                           "marginal_mwpm":graph.observable_parities(marginal.decode(source).corrections)}
            for policy,prediction in predictions.items():
                fail = (prediction!=truth).any(axis=1)
                counts[policy] += int(fail.sum())
                masses[policy] += sum(np.prod([mechanisms[i].probability for i in events[j]]) for j in np.flatnonzero(fail))
        for policy,failure in counts.items():
            result.append({"distance":distance,"latent_order":weight,"policies":policy,
                           "assignments":comb(len(mechanisms),weight),"failures":failure,
                           "rate_product_sum":float(masses[policy])})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args = parser.parse_args()
    path = args.destination
    path.mkdir(parents=True,exist_ok=False)
    independent_rows,orbits = [],[]
    for d in (5,7):
        data,classes = independent(d,3)
        independent_rows.extend(data)
        orbits.extend(classes)
        print("exhaustive",d,flush=True)
    table(path/"physical.csv",independent_rows)
    table(path/"orbits.csv",orbits)
    table(path/"leading_mwpm.csv",[first_matching_order(d) for d in (5,7,9,11,13,15)])
    table(path/"latent.csv",latent_orders(7))


if __name__ == "__main__":
    main()
