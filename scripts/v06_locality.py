"""Reproduce low-order counts and verify the leading-coefficient separation."""

import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

from mqd.codes import toric_code
from mqd.decoders import MatchingDecoder
from mqd.locality import GuardedPairs
from v03_exact import weight_examples
from v04_confidence import table


def setup(distance, radius):
    graph = toric_code(distance).x
    matcher = MatchingDecoder(graph,np.full(len(graph.edges),.055))
    return graph,GuardedPairs.build(graph,radius),matcher


def options(graph, guard, matcher, source, truth):
    shots,edges = guard.candidates(source)
    shifted = source[shots].copy()
    shifted[np.arange(len(shots))[:,None],graph.edges[edges]] ^= True
    tails = matcher.decode(shifted).corrections
    signatures = graph.observable_parities(tails)^graph.observables[:,edges].T
    failed = (signatures^truth[shots]).any(axis=1)
    any_single = np.zeros(len(source),bool)
    any_single[shots[failed]] = True
    return any_single, int(failed.sum())


def replay(graph, matcher, source, prefix):
    residual = source^graph.syndrome(prefix)
    total = matcher.decode(residual).corrections^prefix
    assert np.array_equal(graph.syndrome(total),source)
    return total


def census(d, radius):
    graph, guard, matcher = setup(d,radius)
    edge_order = sorted(range(len(graph.edges)),key=lambda e:tuple(sorted(graph.edges[e])))
    inverse = np.argsort(edge_order)
    alternate_graph = type(graph)(graph.nodes,graph.edges[edge_order],graph.observables[:,edge_order])
    alternate_guard = GuardedPairs.build(alternate_graph,radius)
    for weight in range(d//2+1):
        counts = dict.fromkeys(("single","simultaneous","sequential","any_single","marked_single",
                               "endpoint_lex_sequential","endpoint_lex_single"),0)
        for _,error in weight_examples(len(graph.edges),weight,chunk=2048):
            source = graph.syndrome(error)
            truth = graph.observable_parities(error)
            for method in ("single","simultaneous","sequential"):
                chain = replay(graph,matcher,source,guard.predecode(source,method))
                counts[method] += int((graph.observable_parities(chain)^truth).any(axis=1).sum())
            for method in ("single","sequential"):
                prefix = alternate_guard.predecode(source,method)[:,inverse]
                chain = replay(graph,matcher,source,prefix)
                counts["endpoint_lex_"+method] += int((graph.observable_parities(chain)^truth).any(axis=1).sum())
            cases,marked = options(graph,guard,matcher,source,truth)
            counts["any_single"] += int(cases.sum())
            counts["marked_single"] += marked
        yield {"distance":d,"weight":weight,"radius":radius,"faults":comb(len(graph.edges),weight),**counts}


def leading_orbits(d, weight, radius):
    """At prime d and weight < d, all translation orbits have size d²."""
    n = d*d
    assert d in (3,7) and 0 < weight < d
    graph, guard, matcher = setup(d,radius)
    translations = np.empty((n,2*n),dtype=int)
    edge_ids = np.arange(2*n)
    origin = edge_ids % n
    y,x = divmod(origin,d)
    axis = edge_ids//n
    for index in range(n):
        yy,xx = divmod(index,d)
        translations[index] = axis*n+((y-yy)%d)*d+(x-xx)%d
    representatives = []
    for fence,pool in ((0,range(1,2*n)),(n,range(n+1,2*n))):
        for tail in combinations(pool,weight-1):
            support = (fence,*tail)
            shift = [e%n for e in support if e//n==fence//n]
            canonical = min(tuple(np.sort(translations[i,list(support)])) for i in shift)
            if canonical == support:
                representatives.append(support)
    assert len(representatives)*n == comb(2*n,weight)
    counts = dict.fromkeys(("baseline","single","simultaneous","sequential","any_single","marked_single",
                           "disagree_between_proposals"),0)
    for index in range(0,len(representatives),2048):
        ids = np.array(representatives[index:index+2048])
        bits = np.zeros((len(ids),2*n),bool)
        bits[np.arange(len(ids))[:,None],ids] = True
        source = graph.syndrome(bits)
        truth = graph.observable_parities(bits)
        for method in ("baseline","single","simultaneous","sequential"):
            prefix = np.zeros_like(bits) if method=="baseline" else guard.predecode(source,method)
            chain = replay(graph,matcher,source,prefix)
            error = (graph.observable_parities(chain)^truth).any(axis=1)
            counts[method] += int(error.sum())
            if method=="single":
                single = error
        failures, marked = options(graph,guard,matcher,source,truth)
        counts["any_single"] += int(failures.sum())
        counts["marked_single"] += marked
        eligible = np.zeros(len(bits),bool)
        eligible[guard.candidates(source)[0]] = True
        counts["disagree_between_proposals"] += int(((single!=failures)&eligible).sum())
    if d > 3:
        expected = 2*d*comb(d,weight)+(2*d*d*(2*weight+2) if radius==d//4 else 0)
        assert all(counts[k]*n == expected for k in ("single","simultaneous","sequential"))
        assert counts["disagree_between_proposals"] == 0
    return {"distance":d,"weight":weight,"radius":radius,"orbits":len(representatives),
            "physical_faults":len(representatives)*n,**{key:value*n for key,value in counts.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--leading",action="store_true")
    args = parser.parse_args()
    args.destination.mkdir(parents=True,exist_ok=True)
    if args.leading:
        result = [leading_orbits(7,4,r) for r in (1,2)]
        table(args.destination/"leading_d7.csv",result)
        return
    rows = []
    for d in (3,5,7):
        for r in (0,1):
            rows.extend(census(d,r))
        print("repository census",d,flush=True)
    table(args.destination/"census.csv",rows)


if __name__ == "__main__":
    main()
