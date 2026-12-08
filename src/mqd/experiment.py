"""Paired Monte Carlo evaluation with explicit failure accounting."""

from dataclasses import asdict, dataclass
from hashlib import sha256
from importlib.metadata import version
from itertools import product
from math import sqrt
from pathlib import Path
from time import perf_counter_ns
import csv
import json
import platform
import tempfile

import numpy as np

from .codes import Bits, Graph, planar_code, spacetime_graph, toric_code
from .config import Experiment
from .decoders import Decoder, LocalToricDecoder, MatchingDecoder, ResidualMatching
from .noise import PauliNoise, sample_faults


def wilson(count: int, shots: int) -> tuple[float, float]:
    z = 1.959963984540054
    rate = count / shots
    denominator = 1 + z * z / shots
    center = (rate + z * z / (2 * shots)) / denominator
    half = z * sqrt(rate * (1 - rate) / shots + z * z / (4 * shots * shots)) / denominator
    return (0.0 if count == 0 else center - half, 1.0 if count == shots else center + half)


@dataclass
class Counts:
    syndrome_failures: int = 0
    logical_failures: int = 0
    fallback_shots: int = 0
    candidate_only_failures: int = 0
    mwpm_only_failures: int = 0
    correction_edges: int = 0
    decode_time_ns: int = 0


def _sector_decoders(
    cfg: Experiment, graph: Graph, edge_order: np.ndarray | None, distance: int, rates: np.ndarray,
) -> dict[str, Decoder]:
    matching = MatchingDecoder(graph, rates)
    decoders: dict[str, Decoder] = {"mwpm": matching}
    if edge_order is not None:
        for name, rule in (("adjacent", None), ("diffusion", cfg.diffusion)):
            if name in cfg.decoders or f"{name}_mwpm" in cfg.decoders:
                local = LocalToricDecoder(distance, edge_order, rule)
                decoders[name] = local
                decoders[f"{name}_mwpm"] = ResidualMatching(graph, local, matching)
    return {name: decoders[name] for name in cfg.decoders}


def _cell(cfg: Experiment, d: int, p: float, measurement: float) -> list[dict]:
    code = (toric_code if cfg.geometry == "toric" else planar_code)(d)
    noise = PauliNoise(cfg.pauli_fractions)
    repeated = cfg.rounds != 1 or measurement != 0
    spatial = (code.x, code.z)
    graphs = tuple(spacetime_graph(g, cfg.rounds) for g in spatial) if repeated else spatial
    orders = None if repeated else code.toric_edge_orders
    sectors = []
    for index, (graph, rate) in enumerate(zip(graphs, noise.marginals(p), strict=True)):
        data_edges = cfg.rounds * code.qubits
        rates = np.full(len(graph.edges), rate)
        rates[data_edges:] = measurement
        order = orders[index] if orders is not None else None
        decoders = _sector_decoders(cfg, graph, order, d, rates)
        for decoder in decoders.values():
            decoder.decode(np.zeros((1, graph.nodes), dtype=bool))
        sectors.append(decoders)

    # Stable across grid/decoder order and independent across cells.
    design = [cfg.seed, cfg.geometry, d, float(p), cfg.rounds, float(measurement), cfg.pauli_fractions]
    cell_seed = int.from_bytes(sha256(json.dumps(design).encode()).digest()[:16], "little")
    rng = np.random.Generator(np.random.PCG64(cell_seed))
    counts = {name: Counts() for name in cfg.decoders}
    for start in range(0, cfg.shots, cfg.batch_size):
        shots = min(cfg.shots - start, cfg.batch_size)
        faults = sample_faults(code, noise, rng, p, shots, cfg.rounds, measurement)
        syndromes = tuple(g.syndrome(e) for g, e in zip(graphs, faults, strict=True))
        offset = (start // cfg.batch_size) % len(counts)
        order = cfg.decoders[offset:] + cfg.decoders[:offset]
        failures: dict[str, Bits] = {}
        for name in order:
            stats = counts[name]
            begin = perf_counter_ns()
            results = tuple(
                decoders[name].decode(s) for decoders, s in zip(sectors, syndromes, strict=True)
            )
            stats.decode_time_ns += perf_counter_ns() - begin
            uncleared = np.zeros(shots, dtype=bool)
            logical = np.zeros(shots, dtype=bool)
            fallback = np.zeros(shots, dtype=bool)
            for graph, error, result in zip(graphs, faults, results, strict=True):
                residual = error ^ result.corrections
                uncleared |= graph.syndrome(residual).any(axis=1)
                logical |= graph.observable_parities(residual).any(axis=1)
                if result.fallback is not None:
                    fallback |= result.fallback
                stats.correction_edges += int(np.count_nonzero(result.corrections))
            if (name == "mwpm" or name.endswith("_mwpm")) and uncleared.any():
                raise RuntimeError(f"{name} returned an invalid correction with residual syndrome")
            stats.syndrome_failures += int(uncleared.sum())
            stats.logical_failures += int((logical & ~uncleared).sum())
            stats.fallback_shots += int(fallback.sum())
            failures[name] = uncleared | logical

        for name, failed in failures.items():
            counts[name].candidate_only_failures += int((failed & ~failures["mwpm"]).sum())
            counts[name].mwpm_only_failures += int((~failed & failures["mwpm"]).sum())

    rows = []
    for name, stats in counts.items():
        failed = stats.syndrome_failures + stats.logical_failures
        low, high = wilson(failed, cfg.shots)
        first = sectors[0][name]
        local = first.local if isinstance(first, ResidualMatching) else first
        rows.append({
            "geometry": cfg.geometry, "distance": d, "data_p": p, "measurement_p": measurement,
            "rounds": cfg.rounds, "decoder": name, "shots": cfg.shots,
            "failure_rate": failed / cfg.shots, "failure_ci_low": low, "failure_ci_high": high,
            "logical_failures": stats.logical_failures, "syndrome_failures": stats.syndrome_failures,
            "fallback_shots": stats.fallback_shots, "candidate_only_failures": stats.candidate_only_failures,
            "mwpm_only_failures": stats.mwpm_only_failures, "correction_edges": stats.correction_edges,
            "local_stencil_pass_bound": local.stencil_pass_bound if isinstance(local, LocalToricDecoder) else "",
            "decode_us_per_shot": stats.decode_time_ns / (1000 * cfg.shots),
        })
    return rows


def _source_digest() -> str:
    digest = sha256()
    for path in sorted(Path(__file__).parent.glob("*.py")):
        digest.update(path.name.encode() + b"\0" + path.read_bytes())
    return digest.hexdigest()


def run(cfg: Experiment, destination: Path) -> list[dict]:
    if destination.exists():
        raise FileExistsError(f"Run destination already exists: {destination}")
    rows = [
        row
        for d, p, q in product(cfg.distances, cfg.probabilities, cfg.measurement_probabilities)
        for row in _cell(cfg, d, p, q)
    ]
    destination.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as work:
        stage = Path(work) / "complete"
        stage.mkdir()
        results = stage / "results.csv"
        with results.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        metadata = {
            "config": asdict(cfg), "python": platform.python_version(), "platform": platform.platform(),
            "processor": platform.processor(), "rng": "PCG64", "source_sha256": _source_digest(),
            "libraries": {name: version(name) for name in ("numpy", "pymatching", "scipy")},
            "results_sha256": sha256(results.read_bytes()).hexdigest(),
        }
        (stage / "manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        stage.rename(destination)
    return rows
