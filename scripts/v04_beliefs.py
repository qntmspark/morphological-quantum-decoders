"""Exploratory shortest-path and bounded belief controls on the archived protocol."""

import argparse
from pathlib import Path
import tomllib

import numpy as np

from mqd.codes import toric_code
from mqd.confidence import BinaryScore, calibration_feature, patch_belief_propagation
from mqd.correlated import GeneratorMatching
from v03_holdout import paired_interval
from v04_confidence import (br_interval, exact_probabilities, noise_model, outcomes,
                            predict, reliability, sample, table, train)


def pairing_margin(patches):
    coords = np.indices((7, 7)).reshape(2, -1).T
    source, partner = 24, 25
    cost = np.abs(coords[:, None] - coords[None, :]).sum(axis=-1)
    competitors = np.minimum(cost[source, :, None] + cost[partner, None, :],
                             cost[partner, :, None] + cost[source, None, :])
    margin = competitors - 1 - cost
    pairs = np.triu_indices(49, 1)
    result = []
    for block in np.array_split(patches.reshape(-1,49), max(1,len(patches)//256)):
        active = block.copy()
        active[:, [source, partner]] = False
        feasible = active[:, pairs[0]] & active[:, pairs[1]]
        result.extend(np.where(feasible, margin[pairs], 18).min(axis=1))
    return np.asarray(result)


def features(data):
    return np.column_stack([data.x["geometry"], pairing_margin(data.context)])


def beliefs(graph, noise, data):
    scores = np.empty(len(data.edge))
    for edge in np.unique(data.edge):
        same = data.edge == edge
        scores[same] = patch_belief_propagation(graph, noise, int(edge), data.source[data.row[same]])
    return scores


def evaluate(cfg):
    fit, _, calibration = train(cfg)
    margin_batches = [sample(cell,cfg,cfg["fit_seed"],cfg["fit_shots_per_cell"]) for cell in cfg["cells"]]
    margin = BinaryScore.train(np.concatenate([features(data) for data in margin_batches]),
                               np.concatenate([data.label for data in margin_batches]))
    calibrated_margin = BinaryScore.train(
        calibration_feature(margin.predict(np.concatenate([features(data) for data in calibration]))),
        np.concatenate([data.label for data in calibration]),
    )
    rows = []
    for cell in cfg["cells"]:
        if cell["name"] not in ("independent","strings"):
            continue
        n = cfg["primary_shots_per_seed"] if cell["name"] == "strings" else cfg["exploratory_shots_per_seed"]
        code = toric_code(cell["distance"])
        graph = code.x
        noise, _ = noise_model(cell,code,cfg["shared_fraction"])
        solver = GeneratorMatching(graph,noise)
        exact_tables = {}
        for seed in cfg["holdout_seeds"]:
            data = sample(cell,cfg,seed,n)
            truth = graph.observable_parities(data.faults)
            comparisons = {
                "nonlinear": predict(fit,"nonlinear",data),
                "linear": predict(fit,"linear",data),
                "geometry_path_margin": calibrated_margin.predict(calibration_feature(margin.predict(features(data)))),
                "exact_patch": exact_probabilities(graph,noise,data,exact_tables),
                "belief_propagation_12": beliefs(graph,noise,data),
            }
            lines = {}
            for method, scores in comparisons.items():
                lines[method] = outcomes(graph,data,scores,.85,solver,truth,verify=True)
            linear = lines["linear"][0]
            for method, scores in comparisons.items():
                failed, chosen, _, remaining = lines[method]
                a = int((failed & ~linear).sum())
                b = int((linear & ~failed).sum())
                lo, hi = paired_interval(a,b,n)
                brier_lo, brier_hi = br_interval(scores,comparisons["linear"],data.label,data.row,n,seed)
                ece = sum(abs(row["mean_probability"]-row["edge_frequency"])*row["count"]
                          for row in reliability(scores,data.label))/len(scores)
                rows.append({"cell":cell["name"],"seed":seed,"method":method,"shots":n,"candidates":len(scores),
                             "brier":float(np.mean((scores-data.label)**2)),"ece":ece,
                             "brier_delta_lo":brier_lo,"brier_delta_hi":brier_hi,
                             "accepted":int(chosen.sum()),"accepted_wrong":int((chosen & ~data.label).sum()),
                             "detectors_to_matching":remaining,"logical_failures":int(failed.sum()),
                             "only_method":a,"only_linear":b,"paired_low":lo,"paired_high":hi})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    args.destination.parent.mkdir(parents=True, exist_ok=True)
    if args.destination.exists():
        raise FileExistsError(args.destination)
    table(args.destination,evaluate(tomllib.loads(args.config.read_text(encoding="utf-8"))))


if __name__ == "__main__":
    main()
