# Morphological Quantum Decoders

A numerical testbed for asking whether bounded local dynamics can decode topological quantum memories or reduce the work left to minimum-weight perfect matching (MWPM). Version 0.1 implements a matched comparison of an adjacent-pair cellular automaton, a source-driven diffusion rule, and both rules followed by residual matching.

The [pilot report](docs/pilot-report.md) records results and failure cases. The [design memo](docs/design.md) specifies the code, noise and scoring models. The [literature note](docs/literature.md) places the field rule in prior work, and the [roadmap](docs/roadmap.md) defines the next experiments.

## Run the experiments

Use Python 3.11 or later in an isolated environment. These commands assume it is active and the working directory is the repository root.

```sh
python -m pip install -e ".[plot,test]"
python -m pytest -q
mqd run configs/toric_pilot.toml runs/toric_pilot
mqd run configs/toric_no_diffusion.toml runs/toric_no_diffusion
mqd run configs/planar_smoke.toml runs/planar_smoke
mqd plot runs/toric_pilot runs/toric_pilot/toric_comparison.svg
```

Use a new destination for each run. The checked-in [pilot CSV](benchmarks/toric_pilot/results.csv), [zero-diffusion CSV](benchmarks/toric_no_diffusion/results.csv) and [planar check CSV](benchmarks/planar_smoke/results.csv) include matching manifests with the resolved configuration, RNG, library versions, platform and hashes. Use the recorded library versions for numerical replication. Wall-clock measurements will vary.

## Models and code layout

| Module | Responsibility |
| --- | --- |
| `codes.py` | Toric and unrotated planar CSS decoding graphs, physical-qubit ordering, binary syndrome maps, logical cuts and repeated-readout graph construction |
| `noise.py` | Independent physical Pauli draws and phenomenological measurement flips |
| `decoders.py` | PyMatching adapter, bounded toric stencil, adjacent-pair control and residual matching |
| `config.py`, `experiment.py` | TOML validation, paired trials, failure accounting, uncertainty and run manifest |
| `plot.py` | SVG or raster figure generation from the pilot CSV |
| `tests/` | CSS and homology invariants, repeated readout, exhaustive small matching oracles, local behavior and reproducibility |

The toric pilot uses one perfect syndrome round and bit flips. The sampler also supports phase flips, depolarization and custom Pauli fractions. The planar check uses five rounds with a terminal perfect readout and sectorwise MWPM. Local rules currently have periodic spatial boundaries and a single perfect syndrome round.

## Read the benchmark table

- `syndrome_failures` counts shots with any residual detector after correction. `logical_failures` counts shots with all residual detectors clear and a nontrivial logical class. Their sum is the total failure count. For matching and the hybrids, the sum is the logical failure count.
- `failure_ci_low` and `failure_ci_high` form a pointwise 95% Wilson interval for that total. `candidate_only_failures` and `mwpm_only_failures` are discordant counts from the identical physical shots. Their difference divided by `shots` is the paired difference in failure probability.
- `fallback_shots` counts shots where at least one sector used residual matching. `correction_edges` counts output edges across both sectors including temporal edges in a repeated run. `local_stencil_pass_bound` describes the spatial rule only and includes no matching cost.
- `decode_us_per_shot` is warmed, batched CPU time for both sectors, including any fallback. The timing excludes graph setup, simulation and scoring. It describes this implementation at the recorded batch size.

The included runs are finite-size pilots. They leave circuit-level noise, temporal local processing and threshold fits to subsequent experiments.
