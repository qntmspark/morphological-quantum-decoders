"""Enumerate low weights and audit the v0.2 winding failures."""

import argparse
import csv
from itertools import combinations, islice, product
import json
from pathlib import Path

import numpy as np

from mqd.codes import Graph, toric_code
from mqd.decoders import DiffusionRule, LocalToricDecoder, MatchingDecoder, ResidualMatching
from mqd.recovery import trace_local
from mqd.wave import TaggedDecoder


def indices(bits):
    return np.flatnonzero(bits).tolist()


def closed_failure(graph, error, correction):
    residual = error ^ correction
    incomplete = graph.syndrome(residual).any(axis=1)
    logical = (~incomplete) & graph.observable_parities(residual).any(axis=1)
    return incomplete, logical


def weight_examples(n, weight, chunk=512):
    cases = combinations(range(n), weight)
    while batch := list(islice(cases, chunk)):
        faults = np.zeros((len(batch), n), dtype=bool)
        if weight:
            faults[np.arange(len(batch))[:, None], np.array(batch)] = True
        yield batch, faults


def weight_study(d, weights):
    code = toric_code(d)
    graph, order = code.x, code.toric_edge_orders[0]
    matching = MatchingDecoder(graph, np.full(code.qubits, .06))
    certified = TaggedDecoder(graph)
    decoders = {
        "mwpm": matching,
        "v02_adjacent_hybrid": ResidualMatching(graph, LocalToricDecoder(d, order), matching),
        "v02_diffusion_hybrid": ResidualMatching(graph, LocalToricDecoder(d, order, DiffusionRule()), matching),
        "tagged_greedy": TaggedDecoder(graph, policy="greedy"),
        "tagged_certified": certified,
        "tagged_certified_hybrid": ResidualMatching(graph, certified, matching),
        "tagged_buffered_hybrid": ResidualMatching(graph, TaggedDecoder(graph, buffer=2), matching),
    }
    for weight in weights:
        counts = {name: [0, 0, 0, 0] for name in decoders}
        for _, error in weight_examples(code.qubits, weight):
            source = graph.syndrome(error)
            for name, decoder in decoders.items():
                result = decoder.decode(source)
                bad, logical = closed_failure(graph, error, result.corrections)
                count = counts[name]
                count[0] += len(error)
                count[1] += int(bad.sum())
                count[2] += int(logical.sum())
                if result.fallback is not None:
                    count[3] += int(result.fallback.sum())
        for name, (shots, uncleared, logical, fallback) in counts.items():
            yield {"distance":d, "weight":weight, "decoder":name, "shots":shots, "uncleared":uncleared,
                   "logical_failures":logical, "fallback":fallback}


def orbit(graph: Graph, d: int, case: tuple[int, int]) -> set[tuple[int, int]]:
    lookup = {tuple(sorted(points)): i for i, points in enumerate(graph.edges.tolist())}
    outcomes = set()
    for swap, sx, sy, dx, dy in product((False, True), (-1, 1), (-1, 1), range(d), range(d)):
        edges = []
        for index in case:
            vertices = []
            for vertex in graph.edges[index]:
                y, x = divmod(int(vertex), d)
                if swap:
                    x, y = y, x
                vertices.append(((sy*y+dy) % d)*d + (sx*x+dx) % d)
            edges.append(lookup[tuple(sorted(vertices))])
        outcomes.add(tuple(sorted(edges)))
    return outcomes


def predicts_schedule(case: tuple[int, int]) -> bool:
    a, b = case
    axis_a, axis_b = a//25, b//25
    if axis_a != axis_b:
        return False
    y1, x1 = divmod(a%25, 5)
    y2, x2 = divmod(b%25, 5)
    line_a, line_b = (y1, y2) if axis_a == 0 else (x1, x2)
    pos_a, pos_b = (x1, x2) if axis_a == 0 else (y1, y2)
    direction = (pos_b - pos_a) % 5
    if line_a != line_b or direction not in (2, 3):
        return False
    center = ((pos_a if direction == 2 else pos_b)+1) % 5
    colors = (0, 1, 0, 1, 2)
    return colors[center] < min(colors[pos_a], colors[pos_b])


def failure_catalog():
    d = 5
    code = toric_code(d)
    graph = code.x
    reference = MatchingDecoder(graph, np.full(code.qubits, .06))
    local = LocalToricDecoder(d, code.toric_edge_orders[0], DiffusionRule())
    old_adjacent = LocalToricDecoder(d, code.toric_edge_orders[0])
    reversed_order = LocalToricDecoder(d, code.toric_edge_orders[0])
    reversed_order._layers.reverse()
    policies = [ResidualMatching(graph, inner, reference) for inner in (local, old_adjacent, reversed_order)]
    certified = TaggedDecoder(graph)
    failures: list[dict] = []
    all_cases = []
    reverse_failed = []
    for cases, faults in weight_examples(code.qubits, 2):
        sources = graph.syndrome(faults)
        corrected = [policy.decode(sources).corrections for policy in policies]
        matching = reference.decode(sources).corrections
        guarded = certified.decode(sources).corrections
        logical = [closed_failure(graph, faults, correction)[1] for correction in corrected]
        np.testing.assert_array_equal(logical[0], logical[1])
        all_cases.extend(cases)
        reverse_failed.extend(cases[i] for i in indices(logical[2]))
        for i in indices(logical[0]):
            residual = faults[i] ^ corrected[0][i]
            trace = trace_local(local, sources[i])
            decisions, _ = certified.decisions(sources[i])
            failures.append({"error":list(cases[i]), "syndrome":indices(sources[i]),
                             "v02":indices(corrected[0][i]), "mwpm":indices(matching[i]),
                             "certified":indices(guarded[i]),
                             "residual":indices(residual), "winding":indices(graph.observable_parities(residual)),
                             "first_annihilation":indices(trace[1].correction),
                             "decisions":[{"sources":x.sources,"selected":x.selected,"reason":x.reason}
                                          for x in decisions]})
    failed = {tuple(row["error"]) for row in failures}
    predicted = {case for case in all_cases if predicts_schedule(case)}
    assert failed == predicted and len(failed)==20
    geometric = orbit(graph, d, (1, 3))
    assert failed <= geometric and len(geometric)==50
    return {"distance":d,"enumerated":len(all_cases),"failures":failures,"orbit_size":len(geometric),
            "reverse_schedule_failures":len(reverse_failed),
            "reverse_schedule_overlap":len(failed & set(reverse_failed))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    catalog = failure_catalog()
    (args.output/"cases.json").write_text(json.dumps(catalog,indent=2)+"\n",encoding="utf-8")
    rows=[]
    for d, weights in ((5,(0,1,2,3)),(7,(2,)),(9,(2,))):
        rows.extend(weight_study(d,weights))
        print(f"Exact enumeration complete at distance {d}",flush=True)
    with (args.output/"results.csv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
