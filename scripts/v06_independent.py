"""Pure-Python toric census with a metric pairing DP independent of MQD and PyMatching."""

import argparse
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path


def translation_representatives(d,weight):
    """Exactly one anchored configuration from each free translation orbit."""
    n = d*d
    for anchor in (0,n):
        for rest in combinations(range(anchor+1,2*n),weight-1):
            fault = (anchor,*rest)
            anchored = [e for e in rest if e//n==anchor//n]
            def translate(edge,point):
                y,x = divmod(edge%n,d)
                yy,xx = divmod(point%n,d)
                return edge//n*n+(y-yy)%d*d+(x-xx)%d
            if all(fault < tuple(sorted(translate(e,point) for e in fault)) for point in anchored):
                yield fault


def census(d, top_weight, radii, *, leading_only=False):
    n = d*d
    sites = tuple(divmod(i,d) for i in range(n))
    arcs = [(u, y*d+(x+1)%d) for u,(y,x) in enumerate(sites)]
    arcs += [(u, ((y+1)%d)*d+x) for u,(y,x) in enumerate(sites)]
    boundaries = [(1<<u) | (1<<v) for u,v in arcs]
    labels = [1 if x==d-1 else 0 for y,x in sites] + [2 if y==d-1 else 0 for y,x in sites]

    def path(u,v):
        y,x = sites[u]
        yy,xx = sites[v]
        dy,dx = ((value+d//2)%d-d//2 for value in (yy-y,xx-x))
        return abs(dx)+abs(dy), int(not 0<=x+dx<d)+2*int(not 0<=y+dy<d)

    metric = [[path(u,v) for v in range(n)] for u in range(n)]
    guarded = {r:[sum(1<<j for j in range(n) if j not in (u,v) and
                         min(metric[u][j][0],metric[v][j][0])<=r) for u,v in arcs] for r in radii}

    @lru_cache(maxsize=300000)
    def optimal(syndrome):
        if not syndrome:
            return 0, 1
        bit = syndrome & -syndrome
        u = bit.bit_length()-1
        rest = syndrome ^ bit
        targets, cheapest, signatures = rest, n*n, 0
        while targets:
            bit = targets & -targets
            v = bit.bit_length()-1
            targets ^= bit
            distance, cuts = metric[u][v]
            cost, choices = optimal(rest^bit)
            if cost+distance > cheapest:
                continue
            if cost+distance < cheapest:
                cheapest, signatures = cost+distance, 0
            signatures |= sum(1<<(label^cuts) for label in range(4) if choices & (1<<label))
        return cheapest,signatures

    def eligible(source, guard):
        return [i for i,bits in enumerate(boundaries)
                if (source & bits) == bits and not (source & guard[i])]

    endpoint_order = [tuple(sorted(pair)) for pair in arcs]

    @lru_cache(maxsize=300000)
    def policy(source, radius):
        guard = guarded[radius]
        edges = eligible(source,guard)
        any_sets = []
        for e in edges:
            _, choices = optimal(source^boundaries[e])
            any_sets.append(sum(1<<(label^labels[e]) for label in range(4) if choices & (1<<label)))
        if not any_sets:
            direct = optimal(source)[1]
            return direct,direct,direct,(),direct,direct
        full,forced = source,0
        for e in edges:
            if (full & boundaries[e]) == boundaries[e]:
                full ^= boundaries[e]
                forced ^= labels[e]
        flags = optimal(full)[1]
        simultaneous = sum(1<<(label^forced) for label in range(4) if flags & (1<<label))
        residue,cut = source,0
        while available := eligible(residue,guard):
            e = available[0]
            residue ^= boundaries[e]
            cut ^= labels[e]
        flags = optimal(residue)[1]
        sequential = sum(1<<(label^cut) for label in range(4) if flags & (1<<label))
        assert simultaneous == sequential
        endpoint = sorted(edges,key=endpoint_order.__getitem__)
        first = any_sets[edges.index(endpoint[0])]
        residue,cut = source,0
        while candidates := eligible(residue,guard):
            e = min(candidates,key=endpoint_order.__getitem__)
            residue ^= boundaries[e]
            cut ^= labels[e]
        flags = optimal(residue)[1]
        endpoint_sequential = sum(1<<(label^cut) for label in range(4) if flags & (1<<label))
        return any_sets[0],simultaneous,sequential,tuple(any_sets),first,endpoint_sequential

    results = []
    for weight in ((top_weight,) if leading_only else range(top_weight+1)):
        totals = {r: [0]*9 for r in radii}
        supports = translation_representatives(d,weight) if leading_only else combinations(range(len(arcs)),weight)
        for faults in supports:
            syndrome,truth = 0,0
            for e in faults:
                syndrome ^= boundaries[e]
                truth ^= labels[e]
            correct = 1<<truth
            for radius in radii:
                single,batch,sequence,alternatives,first,endpoint_sequence = policy(syndrome,radius)
                row = totals[radius]
                row[0] += 1
                row[1] += single & correct == 0
                row[2] += batch & correct == 0
                row[3] += sequence & correct == 0
                row[4] += any(choice & correct == 0 for choice in alternatives)
                row[5] += sum(choice & correct == 0 for choice in alternatives)
                row[6] += first & correct == 0
                row[7] += endpoint_sequence & correct == 0
                row[8] += any(choice & correct and choice != correct for choice in (single,batch,sequence,first,
                                                                                   endpoint_sequence,*alternatives))
        for radius in radii:
            row = [x*n for x in totals[radius]] if leading_only else totals[radius]
            results.append(dict(zip(("distance","weight","radius","faults","single","simultaneous","sequential",
                                     "any_single","marked_single","endpoint_lex_single","endpoint_lex_sequential",
                                     "tie_sensitive"),(d,weight,radius,*row),strict=True)))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--leading",action="store_true",help="check the full d=7 weight-four census by free translations")
    args = parser.parse_args()
    all_rows = []
    if args.leading:
        all_rows = census(7,4,(1,2),leading_only=True)
    else:
        for d in (3,5,7):
            all_rows.extend(census(d,d//2,(0,1)))
            print("standalone pairing census",d,flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("x",encoding="utf-8") as out:
        json.dump(all_rows,out,indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
