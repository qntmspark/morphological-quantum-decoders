"""Paired repeated-readout trial with bursts and sticky measurement noise."""

import argparse
import csv
from pathlib import Path

import numpy as np

from mqd.codes import toric_code
from mqd.decoders import LocalToricDecoder, MatchingDecoder
from mqd.experiment import wilson
from mqd.online import SyndromeMemory


def measure(d, shots, rounds, p, q, burst_p, sticky, seed):
    code = toric_code(d)
    graph, order = code.x, code.toric_edge_orders[0]
    rng = np.random.default_rng([seed, d])
    fresh = rng.random((rounds, shots, code.qubits)) < p
    burst = rng.random((rounds, shots, d, d)) < burst_p
    fresh[:, :, :d*d] ^= (burst ^ np.roll(burst, 1, axis=-1)).reshape(rounds, shots, -1)
    readout_fault = rng.random((rounds, shots, graph.nodes)) < q
    retains = rng.random((rounds, shots, graph.nodes)) < sticky
    for t in range(1, rounds):
        readout_fault[t] = np.where(retains[t], readout_fault[t-1], readout_fault[t])
    local = LocalToricDecoder(d, order)
    final = MatchingDecoder(graph, np.full(code.qubits, p))
    results = {}
    for retention in (0.0, 0.65):
        memory = SyndromeMemory(graph, local, shots, retention)
        residual = np.zeros((shots, code.qubits), dtype=bool)
        applied = 0
        for faults, readout in zip(fresh, readout_fault, strict=True):
            residual ^= faults
            correction = memory.advance(graph.syndrome(residual) ^ readout)
            residual ^= correction
            applied += int(correction.sum())
        terminal = graph.syndrome(residual)
        residual ^= final.decode(terminal).corrections
        assert not graph.syndrome(residual).any()
        failed = graph.observable_parities(residual).any(axis=1)
        results[retention] = (failed, applied, int(terminal.sum()))
    control = results[0.0][0]
    for retention, (failed, applied, terminal) in results.items():
        failures = int(failed.sum())
        low, high = wilson(failures, shots)
        yield {"distance": d, "shots": shots, "rounds": rounds, "data_p": p, "measurement_p": q,
               "burst_p": burst_p, "sticky_measurement": sticky, "seed": seed, "retention": retention,
               "logical_failures": failures, "wilson_low": low, "wilson_high": high,
               "memory_only_failures": int((failed & ~control).sum()),
               "control_only_failures": int((~failed & control).sum()),
               "online_edges_applied": applied, "terminal_defects": terminal}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    paths = (args.destination, args.destination.parent)
    paths[1].mkdir(parents=True, exist_ok=True)
    rows = [
        row for d in (5, 9, 13) for sticky in (0.0, 0.7)
        for row in measure(d, 3000, 6, 0.025, 0.02, 0.008, sticky, 690176)
    ]
    with paths[0].open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
