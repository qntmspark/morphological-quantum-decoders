# Locality, Logical Ambiguity, and Certified Recovery in Topological Quantum Error Correction

**Technical report.** A local decision can be ambiguous even when global minimum-weight matching has a unique answer. On the odd square torus, an always-commit adjacent pair rule needs an empty guard of radius at least ⌊d/2⌋ to preserve the minimum cost uniformly over exterior defects, and that radius is sufficient. The likelihood of a logical class is a separate question. The study quantifies the distinction with an exact posterior, a preregistered comparison and counterexamples. [Proofs and definitions](theory.md) · [Prior-work and novelty audit](novelty.md)

## Reference and theory results

Fresh v0.3 and v0.4 runs reproduced 26 deterministic numerical artifacts, excluding machine-dependent timings. At distance five the original hybrid failed at weight two. Certified tagged recovery corrected every weight-two fault in both sectors without fallback. Its independent-noise term changed from 20p² to 100p³, the same leading coefficient as direct MWPM. The v0.4 strings comparison reproduced 826 versus 830 logical failures for nonlinear versus matched linear gating across 6,144 paired trials. Its interval crossed zero. Known-generator matching had 559 failures. The archived v0.4 workload and timing measurements show that morphological gating reduced matching traffic while raising logical risk and CPU cost. Repeated-readout and circuit findings remain in the v0.4 report. [v0.3 reference](../../docs/v03-report.md) · [v0.4 reference](../../docs/v04-report.md)

- **Forced marked edge.** Two faults of length r+1 share a radius-r observation and require opposite bits in their minimum-weight solutions. At d=2r+3 the wrong frozen bit makes the minimum completion wind. Larger toruses can instead permit same-class detours.
- **Adjacent-pair certificate.** The minimum guard on the odd torus observes (d²+2d−1)/2 detector bits before compression. For d=9, the first valid radius is four, with 49 of 81 detectors. The pairwise exchange inequality also handles positive weights on closed graphs. The planar relative cycle example demonstrates that individually safe regions can have a logically ambiguous union.
- **Exact fault orders.** Exhaustive d=7 enumeration tested 152,096 weight-three faults for each configured policy. MWPM, the tagged hybrid and both one-pair schedules corrected all of them. The straight winding theorem proves the uniform MWPM weight-four coefficient is 490. The theory and direct matching agree at odd distances 5 through 15. Equality of lower-order counts leaves the first nonzero coefficients of the other d=7 policies open.
- **Correlated fault orders.** At d=7 both matching controls corrected all 196 single-generator faults. At order two, generator MWPM failed on 294 of 19,110 latent fault pairs, versus 1,176 for marginal-weighted physical matching. Each latent subset contributes according to its event rates and the decoder weights remain fixed. Physical weight and latent event order can differ.

[Fault-order tables](../../benchmarks/v05_exact/) · [Guard and causality witnesses](../../benchmarks/v05_oracle/) · [Ambiguity figure](../../benchmarks/v05_figures/ambiguity.svg)

## Exact homology-resolved posterior

The exact solver convolves latent XOR effects over projected syndrome bits and logical cut bits. On a distance-three independent torus it matches full brute force over all 262,144 physical chains. On a correlated test it matches brute force over latent assignments, including duplicate mechanisms and a cross-patch mechanism. Exact marginalization shows how full and local observations redistribute probability across classes relative to a selected reference chain.

The illustrative correlated distance-three toric example has 256 reachable syndromes. Marginal-weighted matching has logical failure probability 18.98%, while full-syndrome logical-class maximum likelihood has 16.12%. Matching is strictly suboptimal in 68 syndromes. The difference concerns the example's actual correlated distribution. Model-aware graphlike matching remains the broad benchmark reference for the distance-nine primary cell. [Exact oracle comparisons](../../benchmarks/v05_oracle/oracle.csv) · [Local and full conditional probabilities](../../benchmarks/v05_oracle/posterior.json)

## Predicting the consequences of a commitment

One prespecified candidate can be proposed on each shot. Geometry with a shortest-path margin, matched fields and local belief propagation each score harm, benefit and unchanged logical success. Training, calibration and final tests use separate seeds. Every shot is completed by the reference. At most one commitment per shot avoids conflating a proposal's counterfactual with simultaneous interventions. The experiment tracks the endpoints removed and the number of shots still requiring fallback.

On distance-nine strings the test contained **49,152 shots and 41,933 proposals**. The prespecified nonlinear-minus-linear multiclass Brier difference was **−0.0000875**, with a paired 95% percentile interval of [−0.0000982, −0.0000770]. The complete interval falls short of the prespecified 0.002 improvement. The bounded model-aware BP control had lower Brier loss in each strings seed than either field. Its additional knowledge of the latent noise model and its smaller observed detector footprint are explicit differences from the matched field comparison. The linear and nonlinear models receive the same 7 × 7 syndrome footprint, numerical stencil and time horizon. Because their deterministic features cannot reveal the exterior, forecasting gains are limited by what the observed defects encode. The analytic four-defect challenge isolates that limitation by giving both cases the same feature values despite different commitment consequences.

| Method at the calibration budget | Proposals committed | Harmful | Beneficial | Final logical failures |
| --- | ---: | ---: | ---: | ---: |
| Direct matching | 0 | 0 | 0 | 4,306 |
| Always commit the selected adjacent pair | 41,933 | 1,849 | 483 | 5,672 |
| Radius-four exchange guard | 2,228 | 0 | 0 | 4,306 |
| Geometry and shortest-path margin | 10,500 | 100 | 27 | 4,379 |
| Matched linear | 10,658 | 99 | 27 | 4,378 |
| Nonlinear | 10,726 | 103 | 27 | 4,382 |
| Local BP | 7,347 | 43 | 13 | 4,336 |

The nonlinear gate removed 21,452 endpoints and added 76 net failures relative to direct matching. Its paired 95% excess-risk interval is 0.082 to 0.227 percentage points. The radius-four exchange guard produced no observed discordance against the correlated fallback in this cell. The pooled paired interval for zero discordances spans roughly ±0.009 percentage points. The proof is for the same metric on both sides of the commitment, so the cross-model result is empirical. Across all proposed edges in the strings cell, 382 physically flipped edges would have made a harmful commitment. There were also 104 beneficial commitments among edges the noise had left unflipped. In the adversarial pair, the nonlinear model assigns the same 0.41% harm probability to both outcomes. At a 0.01 decision threshold, all three tested spatial models would commit both cases and fail one. This two-case experiment tests identifiability and carries no population-frequency estimate. [Frozen protocol](protocol.md) · [Scientific archives](../../benchmarks/v05_risk/) · [Comparative evidence figure](../../benchmarks/v05_figures/evidence.svg)

In the warmed Python profile at the 0.01 cutoff, eight paired 128-shot batches had median total times of 1.57 ms for direct generator MWPM, 13.98 ms for geometry, 21.82 ms for linear and 26.92 ms for nonlinear. The bounded BP control was measured as a Python prototype that builds patch messages repeatedly. Its latency cannot be used to infer the cost of a compiled or cached implementation. The profile splits preprocessing and residual matching time for every cutoff and adds both measurements on the same batch. Hardware communication is estimated from the model. A field stores three 7 × 7 arrays, or 1,176 bytes of float64 concentrations per candidate before integration workspace. Twelve synchronous passes use at most 6,048 scalar transfers along the patch's directed interior neighbor links if every field is exchanged each pass. Communication requirements of global arbitration and matching remain separate from this bound. [Warmed latency](../../benchmarks/v05_risk/profile.csv)

## Causal transfer

The exploratory phenomenological test compares one decision at the first retirement with and without a local commitment. It uses the same lag, observed detector arrivals, sliding-window matching and terminal perfect readout in both arms. The learned features use only arrivals through the chosen retirement. At lag three on sticky readout, direct matching, the linear gate and the nonlinear gate recorded 1,379, 1,379 and 1,380 failures respectively over 2,048 trials in the archived exploratory policy. This did not justify adding the learned gate to the existing Stim circuit decoder. The v0.4 same-sample circuit comparisons and online replay remain available. [First-retirement comparison](../../benchmarks/v05_temporal/results.csv) · [Previous circuit-level study](../../docs/v04-report.md#causal-windows-and-simulated-circuits)

## Evidence and open questions

| Claim | Status | Remaining work |
| --- | --- | --- |
| A correctability statement follows from a support-restricted kernel | Established coding theory reproduced in graph form | Broader CSS and fault-circuit analyses must use their actual syndrome and logical maps. |
| Empty guards below half the odd torus can change the optimal class after committing | Proven under stated geometry, weights and fallback; explicit replays at d=3 through 19 | Weighted and planar exchange thresholds, partial observation beyond the empty guard, and scalable coordination. |
| The oracle returns exact logical-class mass on its stated model | Brute-force checks on independent and correlated instances; local projections agree | Bigger tensor or transfer methods, calibrated joint leakage models and decoder uncertainty under mismatch. |
| Morphology adds a practically useful predictive advantage | The prespecified meaningful effect was not reached. The calibrated nonlinear gate produced four more failures than linear. | Stronger claims would require new information or a different decision problem. No additional reaction family is proposed. |
| The selective method increases throughput | The tested Python policies took longer than direct generator matching. | Distributed baseline comparisons and actual communication measurements at equal logical risk. |
| The empirical atlas estimates an asymptotic threshold | The atlas shows finite-size exact fault orders and analyzed guard boundaries. | An asymptotic noise-threshold study would require an independent scaling design. |

The focused contribution is the sharp empty-guard constraint and its connection to logical regret, supported by exact and sampled studies. The available evidence supports this technical report. The prior-work audit and geometric restrictions remain important before claiming journal novelty. [Reproduction ledger](ledger.md)
