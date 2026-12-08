# v0.3 experiment ledger

The [frozen holdout protocol](v03-protocol.md) was committed before sampling the holdout. The release preserves [v0.1.0](https://github.com/qntmspark/morphological-quantum-decoders/tree/v0.1.0) and [v0.2.0](https://github.com/qntmspark/morphological-quantum-decoders/tree/v0.2.0) on their original tags.

Use the repository root and a Python 3.11+ environment with `python -m pip install -e ".[research,test]"`. The archived Windows/Python 3.12 package versions are in [the constraints file](../requirements-reproduction.txt). Choose empty destination directories.

| ID | Design | Archive |
| --- | --- | --- |
| EX | Exhaustive weight 0–3 at distance 5 and weight 2 at distances 7 and 9, one toric sector plus two-sector regression tests | [Counts and witness cases](../benchmarks/v03_exact/) |
| ALT | Structured alternating faults, two axes and distances 5–25 | [Alternating-row examples](../benchmarks/v03_exact/alternating_rows.csv) |
| H | Prespecified two-seed holdout, 18,432 physical test draws across independent and row-burst conditions | [Paired counts, primary result and batch timing](../benchmarks/v03_holdout/) |
| AT | Exploratory matched field atlas, distinct seed, and reconstruction of the v0.2 field coupling experiment | [Syndrome-conditioned atlas and coupling audit](../benchmarks/v03_atlas/) |
| DEM | Exploratory paired offline Stim and phenomenological detector tests, with two seed blocks and two circuit boundary guards | [Detector comparisons and recorded trace](../benchmarks/v03_detectors/) |
| CPU | Exploratory warmed CPU profiling, with identical corrections required for the cached, live and vectorized implementations | [Timing, profile and tracked memory](../benchmarks/v03_profile/) |

```sh
python scripts/v03_exact.py runs/v03_exact
python scripts/v03_patterns.py runs/v03_exact/alternating_rows.csv
python scripts/v03_holdout.py configs/v03_holdout.toml runs/v03_holdout
python scripts/v03_atlas.py configs/atlas.toml runs/v03_atlas
python scripts/v03_detectors.py runs/v03_detectors
python scripts/v03_profile.py runs/v03_profile
python -m pytest -q
node --test web/tests.mjs
mqd lab dist/lab --serve
```

Compare exact, holdout and atlas counts independently of wall-clock timings. The detector CSV includes per-run time columns. The CPU profile is hardware- and load-dependent. The final CPU table uses the same syndrome batches for every method and includes the added vectorized path. The initial profile is retained alongside it.

The browser case explorer uses the exact archive, and the detector viewer uses the recorded Stim trace. The browser independently decodes each live toric trial. Cross-language tests compare correction edge choices and matched excitation values on paired fixtures.
