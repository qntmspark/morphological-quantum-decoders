"""Warm, repeated, paired CPU timing of the v0.1 matching and hybrid decoders."""

import argparse
import csv
from pathlib import Path
from time import perf_counter_ns
import platform
import json

import numpy as np

from mqd.codes import toric_code
from mqd.decoders import DiffusionRule, LocalToricDecoder, MatchingDecoder, ResidualMatching


def measure(d, p, shots, repeats, batch_size):
    code = toric_code(d)
    graph, order = code.x, code.toric_edge_orders[0]
    rng = np.random.default_rng(690174 + d + round(p*1000))
    source = graph.syndrome(rng.random((shots, code.qubits)) < p)
    begin = perf_counter_ns()
    reference = MatchingDecoder(graph, np.full(code.qubits, p))
    reference_setup = perf_counter_ns() - begin
    setup = {"mwpm": reference_setup}
    local = {}
    for label, rule in (("adjacent", None), ("diffusion", DiffusionRule())):
        begin = perf_counter_ns()
        local[label] = LocalToricDecoder(d, order, rule)
        setup[label + "_mwpm"] = reference_setup + (perf_counter_ns() - begin)
    pipelines = {"mwpm": reference, **{
        name + "_mwpm": ResidualMatching(graph, decoder, reference)
        for name, decoder in local.items()
    }}
    for decoder in pipelines.values():
        decoder.decode(source[:batch_size])
    groups = [source[i:i+batch_size] for i in range(0, shots, batch_size)]
    times = {name: [] for name in pipelines}
    for iteration in range(repeats):
        for name in rng.permutation(list(pipelines)):
            decoder = pipelines[name]
            begin = perf_counter_ns()
            for batch in groups:
                decoder.decode(batch)
            times[name].append((perf_counter_ns() - begin) / shots / 1000)
    ref_times = np.array(times["mwpm"])
    bootstrap = rng.integers(0, repeats, (5000, repeats))
    for name in pipelines:
        recorded = np.array(times[name])
        ratios = recorded / ref_times
        low, high = np.quantile(np.median(ratios[bootstrap], axis=1), [0.025, 0.975])
        fallback_shots, residual_defects = 0, 0
        if name != "mwpm":
            method = pipelines[name].local
            for batch in groups:
                residual = batch ^ graph.syndrome(method.decode(batch).corrections)
                fallback_shots += int(residual.any(axis=1).sum())
                residual_defects += int(residual.sum())
        yield {
            "distance": d, "data_p": p, "decoder": name, "shots": shots, "repeats": repeats,
            "batch_size": batch_size, "cpu_us_per_shot": np.median(recorded),
            "paired_slowdown": np.median(ratios), "ratio_p025": low, "ratio_p975": high,
            "setup_us_one_observation": setup[name] / 1000, "fallback_shots": fallback_shots,
            "residual_defects_to_matching": residual_defects if name != "mwpm" else int(source.sum()),
            "local_stencil_pass_bound": pipelines[name].local.stencil_pass_bound if name != "mwpm" else "",
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--shots", type=int, default=2048)
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--batch-size", type=int, default=128)
    args = parser.parse_args()
    rows = [
        row for d in (5, 13, 25) for p in (0.02, 0.06)
        for row in measure(d, p, args.shots, args.repeats, args.batch_size)
    ]
    args.destination.parent.mkdir(parents=True, exist_ok=True)
    with args.destination.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    args.destination.with_suffix(".json").write_text(json.dumps({
        "python": platform.python_version(), "platform": platform.platform(),
        "rng_seed_rule": "690174 + distance + round(1000*p)", "sector": "X faults only",
        "scope": "one warmed decoder call per batch including local work, residual and fallback"
    }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
