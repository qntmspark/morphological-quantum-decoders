"""Fixed-candidate held-out code-capacity comparison and exact failure witness."""

import argparse
import csv
from itertools import combinations, product
import json
from pathlib import Path
import tomllib

import numpy as np
from scipy.stats import beta, binomtest

from mqd.codes import toric_code
from mqd.decoders import DiffusionRule, LocalToricDecoder, MatchingDecoder, ResidualMatching
from mqd.dynamics import ExcitableWave, GrayScott, ScreenedDiffusion
from mqd.experiment import wilson
from mqd.recovery import FieldToricDecoder, SoftFieldMatching, trace_local


def indices(bits):
    return np.flatnonzero(bits).tolist()


def find_witness():
    """Search all weight-two faults in lexicographic order on the distance-five torus."""
    code = toric_code(5)
    graph, order = code.x, code.toric_edge_orders[0]
    faults = np.zeros((code.qubits * (code.qubits - 1) // 2, code.qubits), dtype=bool)
    faults[np.arange(len(faults))[:, None], np.array(list(combinations(range(code.qubits), 2)))] = True
    syndromes = graph.syndrome(faults)
    matching = MatchingDecoder(graph, np.full(code.qubits, 0.06))
    local = LocalToricDecoder(5, order, DiffusionRule())
    direct = matching.decode(syndromes).corrections
    assert np.all(direct.sum(axis=1) == 2)
    assert not graph.observable_parities(faults ^ direct).any()
    prep = local.decode(syndromes).corrections
    hybrid = ResidualMatching(graph, local, matching).decode(syndromes)
    delta = hybrid.corrections ^ direct
    assert not graph.syndrome(delta).any()
    changed = graph.observable_parities(delta).any(axis=1)
    adjacent = LocalToricDecoder(5, order).decode(syndromes).corrections
    adjacent_changed = graph.observable_parities(
        ResidualMatching(graph, LocalToricDecoder(5, order), matching).decode(syndromes).corrections ^ direct
    ).any(axis=1)
    index = int(np.flatnonzero(changed)[0])
    frames = trace_local(local, syndromes[index])
    return {
        "distance": 5, "enumerated": len(faults), "adjacent_logical_changes": int(adjacent_changed.sum()),
        "diffusion_logical_changes": int(changed.sum()), "error": indices(faults[index]),
        "syndrome": indices(syndromes[index]), "adjacent": indices(adjacent[index]),
        "local": indices(prep[index]), "matching": indices(direct[index]),
        "fallback": bool(hybrid.fallback[index]),
        "hybrid": indices(hybrid.corrections[index]),
        "hybrid_xor_matching": indices(delta[index]), "winding": indices(graph.observable_parities(delta[index])),
        "trace": [{"stage": f.step, "syndrome": indices(f.syndrome), "correction": indices(f.correction)}
                  for f in frames],
    }


def paired_interval(candidate_only, reference_only, shots):
    """Conservative 95% interval using simultaneous exact binomial marginals."""
    def interval(count):
        return (
            beta.ppf(0.0125, count, shots - count + 1) if count else 0.0,
            beta.ppf(0.9875, count + 1, shots - count) if count < shots else 1.0,
        )

    a_low, a_high = interval(candidate_only)
    b_low, b_high = interval(reference_only)
    return a_low - b_high, a_high - b_low


def evaluate(cfg):
    for d, p in product(cfg["distances"], cfg["probabilities"]):
        code = toric_code(d)
        graph, order = code.x, code.toric_edge_orders[0]
        shots = cfg["shots"]
        rng = np.random.default_rng(np.random.SeedSequence([cfg["seed"], d, round(p * 1e6)]))
        errors = rng.random((shots, code.qubits)) < p
        source = graph.syndrome(errors)
        rule = DiffusionRule(cycles=cfg["cycles"], steps=cfg["steps"])
        models = {
            "screened": ScreenedDiffusion(steps=rule.steps, horizontal=0.20, vertical=0.20),
            "anisotropic": ScreenedDiffusion(steps=rule.steps, horizontal=0.30, vertical=0.10),
            "gray_scott": GrayScott(steps=rule.steps, feed=cfg["gray_feed"],
                                    kill=cfg["gray_kill"], injection=cfg["gray_injection"]),
            "excitable": ExcitableWave(steps=rule.steps),
        }
        reference = MatchingDecoder(graph, np.full(code.qubits, p))
        field_decoders = {
            key: FieldToricDecoder(d, order, model, rule) for key, model in models.items()
        }
        variants = {"adjacent": LocalToricDecoder(d, order), "diffusion": LocalToricDecoder(d, order, rule),
                    **field_decoders}
        decoders = {"mwpm": reference, **variants}
        decoders.update({key + "_hybrid": ResidualMatching(graph, decoder, reference)
                         for key, decoder in variants.items()})
        if d <= cfg["soft_max_distance"]:
            decoders["gray_soft"] = SoftFieldMatching(graph, d, p, models["gray_scott"], cfg["soft_strength"])
        ref_failed = None
        for key, decoder in decoders.items():
            result = decoder.decode(source)
            residual = errors ^ result.corrections
            incomplete = graph.syndrome(residual).any(axis=1)
            wrong_logical = ~incomplete & graph.observable_parities(residual).any(axis=1)
            failed = incomplete | wrong_logical
            if key == "mwpm" or key.endswith(("_hybrid", "_soft")):
                assert not incomplete.any(), key
            if ref_failed is None:
                ref_failed = failed
            a, b = int((failed & ~ref_failed).sum()), int((ref_failed & ~failed).sum())
            low, high = wilson(int(failed.sum()), shots)
            delta_low, delta_high = (0.0, 0.0) if key == "mwpm" else paired_interval(a, b, shots)
            yield {
                "distance": d, "data_p": p, "decoder": key, "shots": shots,
                "budget_exhausted": int(incomplete.sum()),
                "logical_failures": int(wrong_logical.sum()), "total_failure": float(failed.mean()),
                "wilson_low": low, "wilson_high": high, "fallback": (
                    int(result.fallback.sum()) if result.fallback is not None else 0
                ), "candidate_only": a, "mwpm_only": b, "delta": (a-b)/shots,
                "delta_low": delta_low, "delta_high": delta_high,
                "mcnemar_p": binomtest(a, a+b, 0.5).pvalue if a+b else 1.0,
            }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    config = tomllib.loads(args.config.read_text(encoding="utf-8"))
    args.destination.mkdir(parents=True, exist_ok=False)
    witness = find_witness()
    (args.destination / "witness.json").write_text(json.dumps(witness, indent=2) + "\n", encoding="utf-8")
    print({key: value for key, value in witness.items() if key != "trace"}, flush=True)
    rows = list(evaluate(config))
    with (args.destination / "results.csv").open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (args.destination / "config.toml").write_bytes(args.config.read_bytes())
    print(f"Wrote {len(rows)} held-out comparisons")


if __name__ == "__main__":
    main()
