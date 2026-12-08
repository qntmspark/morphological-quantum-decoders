"""Construct certified budgets, winding witnesses and exact low-order tables."""

import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

from mqd.codes import toric_code
from mqd.decoders import MatchingDecoder
from mqd.locality import CompletionMetric, GuardedPairs, worst_fault_order
from v04_confidence import table
from v06_independent import census as independent_census


def bits(size, indices):
    result = np.zeros(size,dtype=bool)
    result[list(indices)] = True
    return result


def ids(mask):
    return np.flatnonzero(mask).tolist()


def optimum_witness(d,r,cap):
    m = d//2
    upper = m if cap is None else min(m,cap)
    order = worst_fault_order(d,r,cap)
    if order==m+1:
        return order,0
    q = max(k for k in range(1,upper+1) if max(m+1-k,(k+1)*(r+1))==order)
    return order,q


def path_fault(weight, commitments, guard, bent=False):
    runs = [guard+1]*(commitments+1)
    runs[-1] += weight-sum(runs)
    assert min(runs)>0
    x = 0
    physical,marks = [],[]
    for i,length in enumerate(runs):
        if i == 0 and bent:
            physical.append(-1)
            length -= 1
        physical.extend(range(x,x+length))
        x += length
        if i < commitments:
            marks.append(x)
            x += 1
    return physical,marks


def replay(graph, matcher, guards, name, radius, physical, proposed):
    e = bits(len(graph.edges),physical)
    source = graph.syndrome(e)
    result = []
    for r,guard in guards.items():
        fill = source.copy()
        eligible = set(guard.candidates(source[None,:])[1])
        accepted = [edge for edge in proposed if edge in eligible]
        steps = []
        for edge in accepted:
            assert edge in guard.candidates(fill[None,:])[1]
            fill[graph.edges[edge]] ^= True
            steps.append({"edge":edge,"syndrome":ids(fill)})
        prefix = bits(len(graph.edges),accepted)
        tail = matcher.decode(fill[None,:]).corrections[0]
        chain = prefix^tail
        assert np.array_equal(graph.syndrome(chain),source)
        sites = guard.exterior_check[proposed[0] if proposed else 0].copy()
        sites[graph.edges[proposed[0] if proposed else 0]] = True
        result.append({"radius":r,"commits":accepted,"steps":steps,"remaining":ids(fill),"guard_sites":ids(sites),
                       "fallback":ids(tail),"correction":ids(chain),
                       "winding":ids(graph.observable_parities(e^chain))})
    assert next(x for x in result if x["radius"]==radius)["winding"]
    return {"kind":name,"weight":len(physical),"witness_radius":radius,
            "physical":physical,"proposed":proposed,"syndrome":ids(source),"variants":result}


def geometry(d):
    m = d//2
    graph = toric_code(d).x
    matcher = MatchingDecoder(graph,np.full(len(graph.edges),.055))
    guard = {r:GuardedPairs.build(graph,r) for r in range(m+1)}
    metric = CompletionMetric.build(graph,np.ones(len(graph.edges)))
    levels = []
    for r,pair in guard.items():
        mask = pair.exterior_check[0].copy()
        mask[[0,1]] = True
        levels.append({"radius":r,"sites":ids(mask)})
    budget_mask = metric.distance[1] <= m//2
    if m%2:
        budget_mask |= metric.distance[0] <= m//2
    active = bits(graph.nodes,[0,1])
    assert metric.certifies(0,budget_mask,active,m)
    trials = []
    for label,cap in (("one",1),("two",2),("uncapped",None)):
        w,q = optimum_witness(d,0,cap)
        e,a = path_fault(w,q,0)
        trials.append(replay(graph,matcher,guard,label,0,e,a))
    w,q = optimum_witness(d,m//2,1)
    assert w==m+1 and q==0
    trials.append(replay(graph,matcher,guard,"direct",m//2,list(range(w)),[]))
    if m%2:
        r = m//2
        e,a = path_fault(m+1,1,r,bent=True)
        physical = [d*d if i<0 else i for i in e]
        trials.append(replay(graph,matcher,guard,"bent",r,physical,a))
    if d == 13:
        e,a = path_fault(6,2,1,bent=True)
        trials.append(replay(graph,matcher,guard,"two_bent",1,[d*d if i<0 else i for i in e],a))
    return {"distance":d,"low_weight":m,"cost_radius":m,"correction_radius":m//2,"coefficient_radius":(m+1)//2,
            "partial_sites":ids(budget_mask),"guards":levels,"witnesses":trials}


def one_coefficients(d, small):
    m = d//2
    base = 2*d*comb(d,m+1)
    for r in range((m+1)//2+1):
        if r < m//2:
            lex=any_fault=marks=0
            for support in combinations(range(d),m):
                fault = set(support)
                eligible = [e for e in range(d) if all(((e+sign*j)%d in fault) != (e in fault)
                            for sign in (-1,1) for j in range(1,r+2))]
                bad = sum(e not in fault for e in eligible)
                marks += bad
                any_fault += bad>0
                lex += bool(eligible and eligible[0] not in fault)
            a = r+1
            assert 2*d*marks == 2*d*d*comb(d-2*a-1,m-2*a)
            yield {"distance":d,"radius":r,"fault_order":m,"edge_lex_coefficient":lex*2*d,
                   "some_commit_faults":any_fault*2*d,"marked_failures":marks*2*d,"extra_beyond_mwpm":""}
        else:
            dangerous = m%2 and r==m//2
            additional = 2*d*d*(2*(m+1)+2) if dangerous else 0
            leading = base+additional
            if d == 3:
                leading = next(x["single"] for x in small if x["weight"]==2 and x["radius"]==r)
            yield {"distance":d,"radius":r,"fault_order":m+1,"edge_lex_coefficient":leading,
                   "some_commit_faults":"","marked_failures":"","extra_beyond_mwpm":leading-base}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args = parser.parse_args()
    target = args.destination
    target.mkdir(parents=True,exist_ok=True)
    d_values = range(3,20,2)
    cases = [geometry(d) for d in d_values]
    orders = [{"distance":d,"radius":r,"cap":k if k is not None else "all","worst_fault_order":worst_fault_order(d,r,k)}
              for d in d_values for r in range(d//2+1) for k in (0,1,2,None)]
    table(target/"orders.csv",orders)
    rows = independent_census(3,2,(0,1))
    table(target/"one_coefficients.csv",[row for d in d_values for row in one_coefficients(d,rows)])
    table(target/"observation.csv",[
        {"distance":case["distance"],"cost_radius":case["cost_radius"],
         "correction_radius":case["correction_radius"],"coefficient_radius":case["coefficient_radius"],
         "cost_sites":len(case["guards"][case["cost_radius"]]["sites"]),
         "correction_sites":len(case["guards"][case["correction_radius"]]["sites"]),
         "coefficient_sites":len(case["guards"][case["coefficient_radius"]]["sites"]),
         "partial_budget_sites":len(case["partial_sites"])} for case in cases
    ])
    (target/"atlas.json").write_text(json.dumps({"distances":cases},separators=(",",":"))+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
