# Reproduction ledger

Run the commands from a checkout with Python 3.11+ and the research dependencies. Use the [reproduction constraints](../../requirements-reproduction.txt) for deterministic numerical comparison. The protocol commit is `2ec9b04`; the first holdout ran after that commit. Save fresh outputs under a clean destination.

```sh
python -m pip install -e ".[research,test,browser]" -c requirements-reproduction.txt
python scripts/v05_oracle.py runs/v05_oracle
python scripts/v05_exact.py runs/v05_exact
python scripts/v05_risk.py configs/v05_protocol.toml runs/v05_risk --profile
python scripts/v05_adversarial.py configs/v05_protocol.toml runs/v05_risk/adversarial.csv
python scripts/v05_temporal.py runs/v05_temporal/results.csv
python scripts/v05_figures.py runs runs/v05_figures
python scripts/verify_v05_replay.py benchmarks runs
python -m pytest -q
node --test web/tests.mjs
mqd lab dist/lab --serve
```

| Output | Experimental scope | Evidence |
| --- | --- | --- |
| `v05_oracle` | Exact joint tables on small planar and toric codes, local masks, class summation, constrained matching, and exhaustive metric guards | [Oracle and witnesses](../../benchmarks/v05_oracle/) |
| `v05_exact` | Complete weights 0–3 for distance five and seven, geometric failure orbits, proven leading uniform MWPM coefficients, and distance-seven latent orders 0–2 | [Fault-order tables](../../benchmarks/v05_exact/) |
| `v05_risk` | 49,152 primary and 49,152 exploratory physical trials across four other cells. Separate fitting and calibration, paired seed-specific curves and one analytical adversarial case pair. | [Results](../../benchmarks/v05_risk/) · [Protocol](protocol.md) |
| `v05_temporal` | Exploratory first-retirement prediction with one and three rounds of delay and two measurement persistence settings | [Causal comparisons](../../benchmarks/v05_temporal/results.csv) |
| `v05_figures` | Two SVG and PNG plates drawn only from the archived results | [Figures](../../benchmarks/v05_figures/) |

The verifier compares 23 v0.5 files byte for byte in the recorded environment. The elapsed latency profile is machine- and load-dependent. SVG and PNG comparisons require equivalent fonts and Matplotlib versions. The baseline command `scripts/verify_v04_replay.py` compares the stable v0.4 files and can verify the v0.3 files with `--baseline`. The v0.3 and v0.4 [ledgers](../../docs/v03-ledger.md) give the baseline run commands and archive references. The GitHub Pages check delays a legacy replay's dataset explicitly, exercises older and newer paths, and validates downloads, MathML and mobile widths.
