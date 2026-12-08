# v0.4 experiment ledger

The protocol commit `6288feb` fixes the primary endpoint and held-out seeds before evaluation. Only the strings-cell nonlinear-versus-linear logical contrast is confirmatory. The [root reproduction constraints](../requirements-reproduction.txt) record the reference environment. All commands below run from a repository checkout with `python -m pip install -e ".[research,test]"` and new destinations.

| Run | Design | Archive |
| --- | --- | --- |
| REPRO | v0.3 exact counts, paired holdout, atlas, detector model and warmed CPU profile | [v0.3 ledger](v03-ledger.md) and [release](https://github.com/qntmspark/morphological-quantum-decoders/releases/tag/v0.3.0) |
| ENV | Relative support checks, radius changes, adversarial winding complements and bounded path exploration | [Cases, probes and graph checks](../benchmarks/v04_theory/) |
| CONF | Independent fit and calibration, then five held-out cells. Calibrations, paired counts, threshold effects and fields | [Data](../benchmarks/v04_confidence/) · [Frozen settings](../configs/v04_protocol.toml) |
| AT | Matched initialization and resolution checks across three paired seed blocks and three string lengths | [Finite-time atlas](../benchmarks/v04_atlas/results.csv) |
| BP | Exploratory shortest-path and belief propagation controls on the original independent and strings holdout shots | [Paired results](../benchmarks/v04_beliefs/results.csv) |
| ST | Two lags and three causal policies at two toric distances and horizons, sticky and drifting noise, a labeled leakage proxy, and three Stim distances | [Paired counts, delays and causal trace](../benchmarks/v04_stream/) |
| CPU | Warmed end-to-end timings over the same 128-shot batches | [Profile](../benchmarks/v04_profile/results.csv) |
| FIG | Static plots with archived inputs | [SVG and PNG outputs](../benchmarks/v04_figures/) |

```sh
python scripts/v04_envelopes.py runs/v04_theory
python scripts/v04_confidence.py configs/v04_protocol.toml runs/v04_confidence
python scripts/v04_atlas.py runs/v04_atlas/results.csv
python scripts/v04_beliefs.py configs/v04_protocol.toml runs/v04_beliefs/results.csv
python scripts/v04_stream.py runs/v04_stream
python scripts/v04_profile.py configs/v04_protocol.toml runs/v04_profile/results.csv
python scripts/v04_figures.py runs runs/v04_figures
python scripts/verify_v04_replay.py benchmarks runs
python -m pytest -q
node --test web/tests.mjs
mqd lab dist/lab --serve
```

Run the verifier with `--baseline` on the v0.3 replay. It compares 11 v0.3 and 15 v0.4 scientific files, excluding wall-clock fields. Use the same NumPy, SciPy, PyMatching and Stim versions. Stim's SIMD sampler can produce different seeded batches with a different build or instruction set. The Brier intervals resample at the shot level, where several candidates can be dependent. Seed blocks are visible in the exports. Stim aggregate percentages in the report combine two fixed seed blocks and describe end-of-experiment failures. CPU timings vary with host and load.
