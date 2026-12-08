# Morphological Quantum Decoders

[Explore observation masks](https://qntmspark.github.io/morphological-quantum-decoders/#observations) · [Manuscript package](https://github.com/qntmspark/morphological-quantum-decoders/releases/tag/v0.7.0) · [Reproduction](research/v07/reproduction.md) · [Prior-work audit](research/v07/novelty.md)

![Numerical Gray–Scott concentrations and a curling FitzHugh–Nagumo front on periodic grids](benchmarks/morphology/banner.png)

Can nearest-neighbor classical dynamics recover information encoded in a topological quantum memory? This project compares local field rules, global matching, and hybrids on common syndrome samples. It tracks uncleared syndromes separately from logical errors, and measures whether a reduction in fallback work saves CPU time.

## Quick start

Use Python 3.11 or newer in a virtual environment. Run from a repository checkout.

```sh
python -m pip install -e ".[research,test]"
python -m pytest -q
mqd lab dist/lab --serve
```

The local laboratory opens at `http://127.0.0.1:8765/`. Choose **Load two-fault witness** to replay a distance-five toric example where local preprocessing clears the syndrome and creates a logical error.

Run a configured simulation or regenerate the atlas:

```sh
mqd run configs/toric_pilot.toml runs/toric_pilot
mqd plot runs/toric_pilot runs/toric_comparison.svg
mqd atlas configs/atlas.toml runs/atlas
python scripts/run_study.py configs/holdout.toml runs/holdout
python scripts/run_clusters.py runs/clustering/results.csv
python scripts/time_decoders.py runs/runtime/results.csv
python scripts/run_online.py runs/online/results.csv
python scripts/run_stim.py runs/stim/results.csv
```

Use a fresh output directory when replaying an experiment. The [v0.7 reproduction guide](research/v07/reproduction.md) and [v0.6 ledger](research/v06/ledger.md) give the locality scripts and outputs. Earlier experiments are documented in the [v0.5 ledger](research/v05/ledger.md), [v0.4 ledger](docs/v04-ledger.md), and [v0.3 ledger](docs/v03-ledger.md). Commands for loading syndromes, replaying corrections and evaluating logical risk are in the [Python API guide](docs/api.md).

## What the experiments found

- **Optimal observation masks.** For a budget $1\le B<d$, a static toric mask for the outgoing-cost certificate needs exactly $\lceil (B+1)^2/2\rceil$ observed sites, including endpoints. At distance 13 and budget six, the balanced mask uses 25 sites and the symmetric mask uses 32. [Manuscript](research/v07/manuscript.tex) · [Proof supplement](research/v07/supplement.tex) · [Validation table](benchmarks/v07_validation/observation.csv)

- **Three distinct guard guarantees.** On an odd torus of distance $d=2m+1$, adjacent-pair predecoding needs radius $\lfloor m/2\rfloor$ to correct all faults through weight $m$, $\lceil m/2\rceil$ to preserve the leading MWPM coefficient, and $m$ to preserve optimum cost on every syndrome. The complete distance-seven census gives 1,470 weight-four failures at radius one and 490 at radius two. [Theorem and proofs](research/v06/theory.md) · [Verification ledger](research/v06/ledger.md)

### Preserved v0.5 findings

- **The empty-guard threshold is sharp on an odd torus.** For adjacent pairing under uniform minimum-weight matching, a guard of radius ⌊d/2⌋ suffices. A smaller guard can hide exterior defects that make the same commitment logically harmful. [Proofs](research/v05/theory.md) · [Interactive ambiguity explorer](https://qntmspark.github.io/morphological-quantum-decoders/#ambiguity)
- **Predicting logical commitment risk did not establish a practical nonlinear advantage.** On 49,152 paired strings trials the nonlinear Brier improvement over matched linear was about 0.000088, below the frozen 0.002 target. [Primary result](benchmarks/v05_risk/primary.json)
- **Uniform odd-torus MWPM has an exact leading count.** The first failed faults are precisely the minimum majority subsets of straight winding lines. At distance seven these give 490 weight-four failures. The exhaustive weight-three check found zero. [Fault-order theory](research/v05/theory.md#exact-leading-coefficient-for-uniform-mwpm-on-an-odd-square-torus)

### Preserved v0.4 findings

- **Matched nonlinear confidence did not establish a logical advantage.** On three-edge correlated faults, nonlinear and linear gating failed on 826 and 830 of 6,144 paired trials. The 95% paired difference interval spans −0.207 to +0.082 percentage points. [Primary comparison](benchmarks/v04_confidence/primary.json)
- **Modeling correlated fault generators improved the matching reference.** Its 559 failures compare with 1,276 for marginal MWPM on the same strings cell. The nonlinear gate reduced matching endpoints by 34.7% versus generator MWPM, while increasing failures and wall-clock cost. [Confidence and workload](benchmarks/v04_figures/confidence-and-streaming.svg)
- **Causal windows commit after a fixed lag.** The lab replays recorded arrivals and commitments. On matched Stim shots, the delayed window prototype trailed offline correlated matching. [Causal comparison](docs/v04-report.md#causal-windows-and-simulated-circuits)

### Preserved v0.3 findings

- **v0.3 certified tagged recovery fixes the exact weight-two failure.** It clears the syndrome and returns the correct logical class on every distance-five fault through weight two, with no matching fallback. At weight three, its hybrid has 100 logical failures across 19,600 cases, versus 1,440 for the original diffusion hybrid. [Exact results](benchmarks/v03_exact/results.csv)
- **The holdout did not establish a matching advantage.** In the primary comparison, the certified hybrid recorded 11 failures versus 7 for MWPM in 1,536 paired trials. The paired difference interval includes zero. [Frozen protocol](docs/v03-protocol.md) · [Primary result](benchmarks/v03_holdout/primary.json)
- **Syndrome-conditioned dynamics can change routes and abstentions.** The exploratory atlas found no paired logical disagreement between its matched linear and nonlinear controls. [Atlas comparison](benchmarks/v03_atlas/results.csv)

### Preserved v0.2 findings

- **Clearing the syndrome can change the logical class.** Of all 1,225 two-edge faults on the distance-five torus, 20 produced a logical error after either original hybrid while ordinary minimum-weight matching (MWPM) corrected every pair.
- **Fewer fallback calls can cost more.** In the reproduced pilot at distance 13 and 6% data noise, diffusion reduced calls to fallback matching from 98.75% to 79.58% relative to the adjacent control. Its hybrid had a 9.98% logical failure rate versus 0.78% for plain MWPM. A separate warmed test measured a paired slowdown of 7.28× versus MWPM.
- **The direct field rules did not improve the held-out comparison.** The soft Gray–Scott cost experiment produced small differences in both directions. The morphology atlas produced different autonomous patterns with the same observed failure count across its decoder trials.

The [v0.1.0 baseline](https://github.com/qntmspark/morphological-quantum-decoders/tree/v0.1.0) contains the original [pilot](docs/pilot-report.md), [ablation](benchmarks/toric_no_diffusion/results.csv) and [planar results](benchmarks/planar_smoke/results.csv). The [v0.2.0 release](https://github.com/qntmspark/morphological-quantum-decoders/releases/tag/v0.2.0) and its [report](docs/research-report.md) remain available.

## Platform

| Area | Where to look |
| --- | --- |
| CSS graphs, code-capacity Pauli faults and repeated phenomenological readout | [Geometry and scoring](docs/design.md) |
| Screened and anisotropic diffusion, Gray–Scott and excitable waves, chain recovery and soft costs | [Python API](docs/api.md) |
| Independent circuit-level rotated surface-code reference | [Stim protocol and results](docs/research-report.md#repeated-noisy-readout-and-circuit-checks) |
| Atlas, field descriptors and recovery comparisons | [Atlas CSV](benchmarks/morphology/atlas.csv) and [atlas settings](configs/atlas.toml) |
| Browser worker, replay, exact matcher and 3D field surfaces | [Laboratory](https://qntmspark.github.io/morphological-quantum-decoders/#laboratory) |

The browser lab is a single-sector, perfect-readout educational simulator. It supports toric local rules and a capped exact matcher on toric and planar graphs. The Python experiments evaluate larger lattices and noisy readout. Current data support comparisons under the measured protocols. Thresholds, fully distributed circuit-level decoding and asymptotic resource advantages are open.

## Contribute or cite

The repository is [MIT licensed](LICENSE). See [Contributing](CONTRIBUTING.md), the [changelog](CHANGELOG.md) and [CITATION.cff](CITATION.cff). Cite the software release and the experiment configuration used in any derived result.
