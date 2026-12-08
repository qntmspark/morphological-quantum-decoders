"""Check the exchange-cover theorem using direct matching and integer programs."""

import argparse
import csv
from functools import cache
from itertools import combinations
from math import inf
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array


def distance(d, a, b):
    """Compute periodic distances independently by searching nearby lifts."""
    ax, ay = a % d, a // d
    bx, by = b % d, b // d
    return min(abs(ax - bx + i*d) + abs(ay - by + j*d)
               for i in (-1, 0, 1) for j in (-1, 0, 1))


def graph_edges(d):
    metric = [[distance(d, u, v) for v in range(d*d)] for u in range(d*d)]
    triples = [(a, b, min(metric[0][a]+metric[1][b], metric[0][b]+metric[1][a]),
                1 + metric[a][b]) for a,b in combinations(range(2,d*d),2)]
    return metric, np.asarray(triples, dtype=int)


def minimum_cover(d, edges):
    if not len(edges):
        return ()
    n = d*d-2
    matrix = coo_array((np.ones(2*len(edges)), (np.repeat(np.arange(len(edges)),2),
                        (edges-2).ravel())), shape=(len(edges),n)).tocsc()
    solved = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1),
                  constraints=LinearConstraint(matrix,1,inf), options={"mip_rel_gap":0})
    assert solved.success
    assert abs(solved.fun - solved.mip_dual_bound) < 1e-7
    cover = tuple(map(int,np.flatnonzero(solved.x > .5)+2))
    assert len(cover) == round(solved.fun)
    assert np.all(np.isin(edges,cover).any(axis=1))
    return cover


def exhaustive_small():
    d = 3
    metric, rows = graph_edges(d)
    exterior = tuple(range(2,d*d))

    @cache
    def optima(syndrome):
        """Solve independently by recursively trying every pairing of actual defects."""
        if not syndrome:
            return 0, frozenset({False})
        u, *remaining = syndrome
        best, modes = inf, set()
        for i, v in enumerate(remaining):
            cost, outcomes = optima(tuple(remaining[:i] + remaining[i+1:]))
            cost += metric[u][v]
            if cost < best:
                best, modes = cost, set()
            if cost == best:
                modes.update({True} if (u,v) == (0,1) else outcomes)
        return best, frozenset(modes)

    inspected = 0
    for budget in range(1,d+1):
        finite = rows[rows[:,2] <= budget]
        strict = [(a,b) for a,b,q,e in finite if q <= e]
        weak = [(a,b) for a,b,q,e in finite if q < e]
        for subset in range(1 << len(exterior)):
            mask = {a for i,a in enumerate(exterior) if subset & (1<<i)}
            unobserved = sorted(set(exterior) - mask)
            strong_ok, weak_ok = True, True
            for size in range(0,len(unobserved)+1,2):
                for extra in combinations(unobserved,size):
                    cost, modes = optima((0,1,*extra))
                    if budget == d or cost <= budget:
                        strong_ok &= modes == {True}
                        weak_ok &= True in modes
                        inspected += 1
            assert strong_ok == all(a in mask or b in mask for a,b in strict)
            assert weak_ok == all(a in mask or b in mask for a,b in weak)
    return inspected


def cancellation_examples():
    def chain(pairs):
        return frozenset(tuple(sorted(pair)) for pair in pairs)
    def syndrome(edges):
        defects = set()
        for a,b in edges:
            defects.symmetric_difference_update((a,b))
        return defects
    d=7
    prefix=chain([(0,1)])
    # The two actual one-edge faults end across the canonical row seam.
    original=chain([(6,0),(1,2)])
    shortest=chain([(6,0),(0,1),(1,2)])
    assert distance(d,6,2)==len(shortest) and original==prefix^shortest
    assert len(original)==distance(d,0,6)+distance(d,1,2)<len(shortest)+1
    assert syndrome(original)=={0,1,2,6}
    # The split optimum remains weight two, but the residual tie changes cost.
    a,b=7,43
    through=chain([(a,0),(0,1),(1,b)])
    avoiding=chain([(a,8),(8,1),(1,b)])
    assert len(through)==len(avoiding)==distance(d,a,b)
    assert len(prefix^through)==2 and len(prefix^avoiding)==4
    assert syndrome(prefix^through)==syndrome(prefix^avoiding)=={0,1,a,b}
    assert through^avoiding==chain([(a,0),(0,1),(1,8),(8,a)])


def run(output):
    cancellation_examples()
    inspected=exhaustive_small()
    fields=("distance","budget","outgoing_count","all_optima","some_optimum",
            "outgoing_conflicts","all_conflicts","some_conflicts","all_cover","some_cover")
    records=[]
    for d in range(3,18,2):
        _,rows=graph_edges(d)
        for budget in (*range(1,d//2+2),d):
            candidates=rows[rows[:,2]<=budget]
            all_rows=candidates[candidates[:,2]<=candidates[:,3]]
            some_rows=candidates[candidates[:,2]<candidates[:,3]]
            all_cover=minimum_cover(d,all_rows[:,:2])
            some_cover=minimum_cover(d,some_rows[:,:2])
            outgoing=(2*(d//2+1)**2-1 if budget==d else ((budget+1)**2+1)//2)
            counts=(len(all_cover)+2,len(some_cover)+2)
            if budget<d:
                assert counts==(outgoing,outgoing)
            if d==7 and budget==d:
                assert (outgoing,*counts)==(31,28,25)
            records.append((d,budget,outgoing,*counts,len(candidates),len(all_rows),len(some_rows),
                            " ".join(map(str,all_cover))," ".join(map(str,some_cover))))
    with output.open("w",encoding="utf-8",newline="") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(records)
    print(f"{inspected} exact distance-three mask/completion/budget tests; {len(records)} integer-program pairs")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    run(args.output)
