# Sharp Locality Bounds for Distance-Preserving Predecoding of Topological Quantum Codes

*Working research manuscript. The scope is one sector of the odd square toric code with perfect readout and a uniform edge cost. Literature overlap and novelty are assessed alongside the results.* [Literature audit](novelty.md)

## Abstract

An adjacent-pair predecoder can remove two defect endpoints before global matching, but the amount of exterior information needed depends on the intended guarantee. On the odd square torus of distance $d=2m+1$, the smallest symmetric empty-guard radii for preserving every optimum cost, preserving correction through weight $m$, and preserving the leading logical failure coefficient are $m$, $\lfloor m/2\rfloor$, and $\lceil m/2\rceil$, respectively. The distinction between the last two arises from nonstraight faults at the first failing order. For a cap on commitments, alternating components of the optimum and committed matchings give an exact minimum failing weight. We characterize all first-order single-commit failures below the correction guard, count marked and unique witnesses separately, and independently reproduce reported finite-size counts.

## Main results

The decoder observes toric defects and commits a candidate edge only if both its endpoints are excited and every other defect lies beyond the guard radius from both endpoints. It applies matching to the resulting syndrome, with the original graph and costs. A radius that forces the pair in every optimum is sufficient for any simultaneous collection of disjoint pairs. It also works inductively for sequential commitments when each step rechecks the syndrome and the certified residual-optimum bound is decremented. This extends to budgets and weighted relative graph models under explicit shortest-path and boundary-matching conditions. [Definitions and proofs](theory.md)

| Guarantee | Radius | Distance-seven observed sites |
| --- | ---: | ---: |
| Preserve successful decoding through weight $m$ | $\lfloor m/2\rfloor$ | 8 |
| Preserve first nonzero coefficient | $\lceil m/2\rceil$ | 18 |
| Preserve optimum matching cost for every syndrome | $m$ | 31 |

For a cap $K$, the smallest failing order over legal schedules is

$$
\min\left(m+1,\min_{1\le q\le K}\max\{m+1-q,(q+1)(r+1)\}\right).
$$

The two lexicographic schedules used here attain that minimum. For one commitment and radius below the correction threshold, all first-order failures lie on a straight winding line. The same conclusion does not hold for multiple commitments. The distance-13 example fails at the sharp order six with two commitments and a physical fault that turns off the row. [Proofs and examples](theory.md) · [Policy atlas](../../benchmarks/v06_locality/orders.csv)

When $m=2a-1$ with $a\ge2$, a radius of $a-1$ preserves the MWPM exponent while adding exactly $2d^2(4a+2)$ failures to the leading coefficient of the mandatory single-commit and maximal schedules. The added faults have one bent arm or two oppositely directed transverse arms. Their marked pair is unique. At the next radius, all leading outcomes coincide with direct MWPM. This difference is stronger than a statement about fitted low-noise slopes. [Exact coefficient derivation](theory.md#sharp-preservation-of-the-coefficient)

## Independent verification

The supplied brief stated counts and referred to a Python script and JSON. Its attachment folder contained only the text brief, so this release reconstructs and checks the counts using two implementations. One is a standard-library-only metric pairing dynamic program that tracks **all** optimum logical signatures. The other uses repository parity chains and a PyMatching fallback. They agree across all 158,243 physical faults of weights zero through $m$ at distances 3, 5 and 7. The radius-zero failures are independent of optimum-matching tie selection on this census. Each fault is tested at radii zero and one.

| Distance, weight | Posted single | Posted sequential | Reproduced single | Endpoint-order sequential | Edge-index sequential | Unique faults with a bad mark | Marked failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5, 2 | 10 | 10 | 10 | 10 | 10 | 50 | 50 |
| 7, 3 | 126 | 245 | 126 | 245 | 308 | 294 | 392 |

Here edge-index order sorts by stored oriented physical edge indices. Endpoint order sorts by the ascending pair of detector IDs, regardless of edge orientation. At radius one the tested low-weight failures vanish. The reconstruction identifies a schedule reproducing the reported 245 failures. The missing external source prevents confirming that its author used this exact tie order. [Stand-alone results](../../benchmarks/v06_locality/independent.json) · [Repository census](../../benchmarks/v06_locality/census.csv)

A separate distance-seven weight-four census uses 73,720 translation orbits of size 49, representing all 3,612,280 physical configurations. At prime distance inputs of weight less than seven have no nontrivial translation stabilizer. For these radii the theorem gives a translation-invariant failure class and shows that the added failures have a unique candidate. The program checks the counts for direct, single, sequential and simultaneous policies, and compares individual proposals. Radius one gives **1,470** failures, including 980 beyond direct matching. Radius two gives **490**. It therefore matters whether a study reports only the first failing weight or also its multiplicity. [Weight-four census](../../benchmarks/v06_locality/leading_d7.csv)

## Interpretation and open scope

Smith, Brown and Bartlett already introduced adjustable isolation, closely related winding constructions, and a finite-size estimate of the first failure weight in a phenomenological setting. The contribution here is the exact finite-order result for the specified cap and arbitration models, together with a distinct, sharp coefficient threshold. Beyond Blossom's tight prematches initialize a dual-feasible matching problem that can revise partial assignments. That mechanism preserves exact MWPM through a different correctness argument. There is no speed or circuit-noise claim in this draft. [Smith et al., Appendix A](https://arxiv.org/pdf/2208.04660#page=13) · [Beyond Blossom, Sec. III-A](https://arxiv.org/html/2611.18476v1#S3.SS1)

The weighted and planar results are sufficient certificates only. Tight weighted or boundary thresholds, optimal partial-observation masks, and circuit-level fault exponents are open. The asymmetric example reduces the low-weight guard from 32 to 25 observed sites at distance 13 under a trusted cost budget of six. It estimates observation count without implying the same reduction in runtime. The project retains the earlier negative nonlinear results. This work concerns the consequences of locality and commitment. [Observation data](../../benchmarks/v06_locality/observation.csv) · [v0.5 comparison](../v05/report.md)

[Proof supplement](theory.md) · [Literature and novelty audit](novelty.md) · [Reproduction ledger](ledger.md)
