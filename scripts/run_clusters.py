"""Compare unweighted half-edge union–find growth with matching on the same holdout draws."""

import argparse
from itertools import product
from pathlib import Path
import csv

import numpy as np

from mqd.clustering import ClusterGrowth
from mqd.codes import toric_code
from mqd.decoders import MatchingDecoder
from mqd.experiment import wilson


def evaluate(d, p, shots):
    code = toric_code(d)
    graph = code.x
    rng = np.random.default_rng(np.random.SeedSequence([690173, d, round(p * 1e6)]))
    errors = rng.random((shots, code.qubits)) < p
    input_bits = graph.syndrome(errors)
    control = MatchingDecoder(graph, np.full(code.qubits, p))
    cluster = ClusterGrowth(graph)
    failed = {}
    for key, decoder in (("mwpm",control),("cluster_growth",cluster)):
        residual = errors ^ decoder.decode(input_bits).corrections
        assert not graph.syndrome(residual).any(), key
        failed[key] = graph.observable_parities(residual).any(axis=1)
    for key, indicators in failed.items():
        count = int(indicators.sum())
        low, high = wilson(count, shots)
        yield {"distance":d,"data_p":p,"decoder":key,"shots":shots,"budget_exhausted":0,
               "logical_failures":count,"total_failure":count/shots,"wilson_low":low,"wilson_high":high,
               "candidate_only":int((indicators & ~failed["mwpm"]).sum()),
               "mwpm_only":int((~indicators & failed["mwpm"]).sum())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args = parser.parse_args()
    args.destination.parent.mkdir(parents=True,exist_ok=True)
    rows = [row for d,p in product((3,5,7,9),(.04,.07)) for row in evaluate(d,p,1200)]
    with args.destination.open("x",newline="",encoding="utf-8") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
