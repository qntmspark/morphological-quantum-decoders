# Research report — v0.3.0

## Exact result

Certified source-tagged recovery corrects every distance-five configuration through weight two in each CSS sector, with no matching fallback needed. The archived enumeration also covers weight-two faults at distances seven and nine and all 19,600 weight-three X faults at distance five. The latter gives 100 logical failures for the certified hybrid and 1,440 for the original diffusive hybrid. Standalone certification leaves 9,150 weight-three syndromes unresolved, which separates its conservative decisions from the hybrid's results.

The original 20 weight-two failures are a schedule-selected subset of a 50-case symmetry orbit. Every failure leaves a five-edge winding loop. The old hybrid starts at $20p^2$ for fixed distance five under independent X noise. The certified hybrid starts at $100p^3$. The [derivation and limits](v03-topology.md) separate this low-weight guarantee from the behavior of arbitrary syndromes and give an explicit adversarial family for larger odd distances.

## Held-out error rates

The [frozen primary test](v03-protocol.md) compared the certified hybrid with ordinary MWPM at distance nine and 4% independent data noise. In 1,536 paired shots, the hybrid failed 11 times, and MWPM failed 7. Four shots failed only for the hybrid, and none failed only for MWPM. The excess was **0.26 percentage points**, with a conservative paired 95% interval of **−0.23 to +0.73 percentage points** and exact McNemar p = 0.125. The interval includes positive and negative effects. The certified policy sent 5,752 defect endpoints to matching, versus 17,896 for direct matching in these two blocks.

Across the full descriptive grid, certified recovery plus matching had 635 failures, the buffered version 539, MWPM 538, union–find-style cluster growth 724, and the original diffusion hybrid 1,783. These sums mix distances and noise models. The buffered method's near-equal count does not establish equivalence. All complete solvers returned valid syndrome clearance. The archive preserves the local unresolved and closed logical counts, each seed block and its paired discordance. [Holdout counts](../benchmarks/v03_holdout/results.csv)

## What the dynamics changed

Replaying the v0.2 Gray–Scott coupling on all 384 original sources shows changing field values with **identical first proposals, local corrections, final corrections and logical error indicators** across the 25 feed–kill settings. The invariance was therefore at the recovery-decision level as well as at the aggregate error level. [Coupling audit](../benchmarks/v03_atlas/v02_coupling.csv)

The v0.3 atlas uses the same measured syndrome to drive a matched linear two-channel control and a FitzHugh–Nagumo-type nonlinear perturbation. The two treatments share numerical steps, stencil, source strength, route score and fixed gate. Across nine settings, the nonlinear field changed ungated route ranking on 0–2 of 256 shared shots per cell and gated recovery on 0–6. No observed logical indicator changed across those comparisons or across the paired holdout. The experiments show that the field can affect ranking and deferral. They give no evidence here that excitation improves logical decoding. Spectral entropy and collision counts were evaluated as exploratory ambiguity descriptors on the shared source set. Their scores include potential defect-density confounding and have no independent prediction holdout. [Conditioned atlas](../benchmarks/v03_atlas/results.csv)

## Offline detector graph prototype

The Stim variant converts the graph used by PyMatching into measured-detector edges, logical masks and virtual boundary links. The wave stage proposes only isolated single-edge pairs. It can exclude direct-boundary detectors, expand that exclusion by a graph hop, and defer when an alternative two-edge path is at least as cheap locally. The global solver uses the identical graphlike decomposition for both methods. Correlation-aware reweighting is disabled. The prototype validates every reconstructed correction against its measured syndrome and the predicted observable mask.

Across 24,576 rotated-memory shots, MWPM had 105 logical failures. The direct-boundary guard had 106 and sent 113,880 endpoints, versus 146,028 for MWPM. The expanded guard matched MWPM's shot-by-shot outcomes and sent 137,176 endpoints. In 12,288 separate phenomenological toric trials the hybrid had 238 errors versus 203. These are offline spacetime comparisons; they use the full detector history and supply no causal circuit-level result. [Detector data](../benchmarks/v03_detectors/results.csv)

## Performance and locality

The [CPU profile](../benchmarks/v03_profile/) identifies dense field relaxation and four-direction selection in the original diffusion hybrid as the main timed stages. Its four-way partition and argmax materialize or scan dense per-shot arrays even when only a few detectors are active. The tagged implementation launches waves only at defect sources. Each source front is inhibited after first arrival at a site; equal arrivals for that source retain their predecessor choices. The source-specific flood takes one hop per tick. The periodic radius-two neighborhood has at most 13 site records per source, and at most 13 origin labels at a site. Each label needs at least $\lceil\log_2(d^2)\rceil$ bits, plus a tick, occupied state and predecessor direction or mask. The CPU implementation uses Python objects, so this is a communication-state estimate.

The offline emulator currently discovers connected components centrally. The candidate groups fit the stated size cap, but traversal of large rejected components can still be nonlocal. The wave radius characterizes information movement in the flood only. Matching, detector-graph setup, cached tables and browser orchestration are distinct operations. The nonlinear controls use a separate fixed-depth two-channel stencil and field-gate calculation. No hardware timing claim follows from the stencil depth.

The profile compares uncached propagation, a cached geometry table, and a vectorized fast path for shots whose adjacent defect components contain at most two sites. The fast path agrees edge-for-edge with the generic rule. It handles larger or denser components through the generic implementation. Warm batch timing and empirical p95 are measured separately from the logical holdout. The benchmark does not show an accuracy–throughput advantage over optimized MWPM.

At distance 13 and 0.5% bit flips, median times per 128-shot batch were 7.69 ms for cached tagged recovery, 2.41 ms for the vectorized variant, and 0.269 ms for MWPM. At 4% noise, the vectorized variant took 39.87 ms versus 38.73 ms for the generic cached method. The vectorized unit of execution helps isolated patterns when enough shots can avoid the general component policy.

## Scientific contribution and next limits

The exact counterexample, the support-certificate guarantee under an explicit low-weight assumption, and the matched tests provide a research-software contribution. The experiments demonstrate fewer failures than the old hybrid on the tested distributions. They do not support a logical benefit from nonlinearity, competitive end-to-end latency versus MWPM, or a threshold claim. Next steps include bounded component rejection, calibrated confidence on correlated holdouts, faithful message-passing controls, and causal circuit windows with explicit boundary and time budgets.
