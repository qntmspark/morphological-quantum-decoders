# Research report — v0.2.0

The continuation reproduces v0.1 and tests three ways to use a field: apply direct recovery edges, apply them before matching, or change matching costs without committing edges. The experiments support a failure mechanism and a resource measurement. They leave threshold behavior unresolved.

## Preserved baseline and exact failure

A fresh process reproduced all 162 v0.1 benchmark rows after removing the wall-clock column. The original 23 tests passed. The toric, no-diffusion and planar CSVs, manifests and original pilot figures are retained under the baseline tag. On Linux, Git preserves the archived line endings so the manifest hashes remain meaningful.

At distance five, the [witness](../benchmarks/holdout/witness.json) uses error edges 1 and 3 in the first horizontal row and produces defects 1, 2, 3 and 4. The adjacent pass flips edge 2, taking the interior pair. The diffusion rule routes the two survivors across the seam through edges 0 and 4. The completed local recovery has no residual defects, so matching is skipped. Its XOR with the MWPM correction is the entire first horizontal cycle. That cycle crosses the first cut an odd number of times. On all 1,225 weight-two faults, MWPM succeeded, while each original hybrid made 20 logical mistakes. These counts describe exhaustive weight-two errors with equal enumeration weight rather than a physical-noise rate.

## Timing and resources

Seven warmed timing repetitions reused the same 2,048 one-sector syndromes per condition, in batches of 128, with rotating randomized method order. Timing includes the local pass, residual construction and any matching call. Setup is reported separately as a single observation. The intervals are percentile bootstrap summaries of the paired timing ratio across repetitions; they describe this host and run. [Raw timing summaries](../benchmarks/runtime/results.csv)

At distance 13 and p = 0.06, the reference gave matching 69,026 input defects. The diffusion hybrid gave it 4,980 residual defects across 1,610 fallback shots, with a paired median slowdown of **7.28×** (bootstrap interval **5.94–7.80×**). Ratios exceeded 1 across all six timed conditions. This confirms that fallback fraction or endpoint count alone is insufficient as a proxy for end-to-end decoding cost.

The bounded toric methods use a one-edge stencil per pass. Arbitrations can read a neighboring cell and follow a synchronized edge-color schedule. The v0.1 odd-distance schedule has a 51-pass upper bound; the six-iteration holdout schedule has a 57-pass bound. Float64 scalar fields need at least 8 bytes per site per live field, and the Gray–Scott state uses two such fields before temporaries. The online filter adds a float64 per site. Corrections and site occupancy add one Boolean per physical edge or check. NumPy vectorization creates additional copies and scratch arrays. These are algorithmic state counts; hardware memory traffic, fixed-point accuracy, accelerator throughput and service-tail latency have not been measured. The weighted and residual matching stages are global.

## Held-out and exploratory comparisons

The [fixed holdout](../configs/holdout.toml) used 19,200 shots over distances 3, 5, 7, 9, 13, 17, 21 and 25 and bit-flip rates of 4% and 7%. The tested field families were fixed before reading holdout outputs. They shared paired faults and equal field-update counts. Each candidate's [result table](../benchmarks/holdout/results.csv) includes disjoint budget-exhausted and closed logical failures, Wilson rate intervals, and paired discordance counts. The conservative paired difference interval subtracts simultaneous exact binomial intervals for the two discordant categories. The exact McNemar p-values are per cell and unadjusted for multiplicity. These are exploratory contrasts. An invalid correction from a complete solver aborts its run.

All direct local variants failed more often than MWPM in all 16 cells. Gray–Scott residual matching had more closed logical errors than MWPM in all 16; 12 cells had a paired excess interval above zero. The implemented unsigned excitable field was indistinguishable from the adjacent control in the reported outcome counts. Without source labels, overlapping unsigned fronts frequently give a local tie. The counts alone do not identify whether every correction was identical.

The soft-cost rule never commits a local edge. It has lower observed error counts in three of eight tested cells and higher counts in two. Every pointwise paired interval includes zero. Its reference code rebuilds the weighted graph for each active shot, so it makes no runtime claim. The cost discount is heuristic. Weight strength, alternative field coupling and confidence calibration require independent studies.

The [clustering reference](../benchmarks/clustering/results.csv) used the identical first eight holdout cells. It grows unweighted half edges around odd clusters, merges with union–find and peels the resulting forest. It cleared all syndromes and gave more logical failures than MWPM in every cell. At distance 9 and p = 0.07, cluster growth failed on 75 shots versus 48 for matching. This reference uses full graph sweeps per growth tick, with no claim to the published implementation's runtime bound.

## Morphology atlas

The [atlas](../benchmarks/morphology/atlas.csv) uses 25 feed–kill pairs, one 108×108 periodic realization per cell, and 2,200 Euler steps. It reports spatial standard deviation, spectral entropy, an inverse radial spectral centroid, threshold-sliced component count, and RMS change over 64 steps. These descriptors characterize finite snapshots. In the same table, a separate syndrome-seeded simulation applies Gray–Scott local recovery plus matching to 384 common distance-nine toric shots at 6% p. Autonomous runs and syndrome trials start from different initial conditions. The atlas is generated with [this configuration](../configs/atlas.toml) and the `mqd atlas` command.

All 25 configurations yielded 37 logical failures on those syndrome trials, compared with 9 for MWPM. The response has zero variance, leaving rank correlation with morphology undefined on this grid. The classifier distinguishes near-uniform fields and numbers of superlevel domains. It does not establish phase boundaries or label chaos from a static image. The FitzHugh–Nagumo illustration uses a seeded excitation front and displays the activator numerically; it is separate from the paired Gray–Scott study.

## Repeated noisy readout and circuit checks

The [online experiment](../benchmarks/online/results.csv) compared the same bounded adjacent rule with retention 0 or 0.65 and a fixed evidence threshold of 0.55. The decoder consumed only the current reported syndrome and its previous state. Data faults combine independent flips with same-row adjacent-edge bursts. Measurement faults have marginal rate 2%, with either no temporal dependence or a 70% probability of retaining the previous fault at a site. A terminal perfect readout and MWPM completed both variants. Retention yielded more logical failures in five of six cells. At distance nine under sticky measurements, it failed on 1,833 of 3,000 shots compared with 1,715 for the memoryless control. The comparison assesses this filter and end-of-run closure protocol.

The separate [Stim experiment](../benchmarks/stim_rotated/results.csv) used a generated rotated-memory-Z circuit at distances 3, 5, 7 and 9, with rounds equal to distance and two equal-location noise settings. A PyMatching graph derived from its detector error model decoded 4,000 shots per cell. This verifies a working circuit-level reference under its own geometry, observable and sampling conventions. The continuation did not apply morphology to that circuit detector graph.

## Remaining questions

The priority is to avoid committing a locally plausible but winding recovery. Test source-tagged fronts or parity-certified contractible clusters against fixed-budget local message passing, full union–find and global matching. Quantify memory and communication for source IDs and backtracking. Use holdout seeds and a prespecified comparison endpoint before selecting a method. Extend the atlas over initialization and resolution, then test whether descriptor variation persists in **syndrome-coupled** runs. Additional activator–inhibitor models, conductance adaptation and quantitative finite-size or threshold studies remain separate hypotheses.
