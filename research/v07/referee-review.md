# Adversarial referee-style review

This report reviews the v0.6 mathematical draft. It represents a separate adversarial reading and computational cross-check within the project, without external peer review.

## Overall assessment

The three symmetric guard claims survive for one perfect-readout sector of an odd square torus with positive unit edge costs. The original presentation needs major clarification around which policies are quantified over, geodesic XOR versus metric cost, and the completeness of the coefficient classification. The revised manuscript and supplement make those distinctions explicit.

## Major findings and resolutions

1. **Cost preservation is an exchange claim or a budget claim.** An all-syndrome split has two former partners at distance at most (2m), so the exchange can cost (2m+1). The lower-budget proof instead uses an independent feasible chain. The four-defect necessity witness is now fully specified. Enumerating its three pairings verifies strict loss, and the forced edge cannot occur in the shorter residual geodesic and cancel out. This includes distance three.

2. **Count only commitments in nontrivial open components.** The original treatment could be read as charging every committed edge twice. The revision gives separate arguments for alternating cycles, including a repeated matched edge represented by a parallel link, open paths, and isolated original links. The total certified upper bound is on physical XOR weight. Equality with metric matching cost is needed only for unrestricted physical optima, and follows from the two decomposition inequalities.

3. **Sequential eligibility and radius-zero proposals need different statements.** The deleted pair lies outside the guard of each remaining occupied endpoint at its deletion, forbidding newly eligible pairs for a common symmetric radius. At radius zero a conflict between proposals is legal, while overlapping commitments are excluded. Changing the radius or using an adaptive mask needs the updated cost certificate and cannot use this eligibility-invariance argument.

4. **Cap sharpness needs an arbitration witness.** The lower bound applies to all legal schedules. At positive radius each intended gap is uniquely eligible in its neighborhood. At radius zero the seam construction makes both studied mandatory lex orders choose each gap before true neighboring edges. The final unoccupied section has at least two edges. A policy allowed to defer may avoid these failures. Finite-radius cap orders cannot be extrapolated to the overlapping radius-zero rule in Smith et al.

5. **Coefficient classification must reason about physical supports and ties.** A one-coordinate winding with weight at most (d+1) is necessarily a length-(d) straight cycle. Two windings need at least (2d). At the intermediate radius a harmful one-commit decision cannot occur in any global optimum on a nonstraight support. Consequently every physical decomposition forces two length-(a) arms and no unused edges. Only the bent and opposed transverse endpoint lifts make new winding. A two-commit recovery on the resulting four-defect case is too short to fail. The exact structured distance-eleven check tests the one-mark supports and both wrapping classes with an independent recursive solver and PyMatching.

6. **Multiplicity depends on which object is counted.** False eligible marks, distinct physical supports and first-mark outcomes are different finite sums. The distance-seven low-weight results reproduce 392 marked witnesses, 294 distinct supports having a bad possible mark, and 126 mandatory single-commit failures for the stated ascending physical-edge order. The sequential counts 245 and 308 come from different orders. The (d=3) coefficient exception uses explicit enumeration. A distance-thirteen two-commit example disproves a universal straight-support classification at first failure.

7. **Orbit reduction requires both free action and invariant outcomes.** At (d=7) every nonidentity translation has order seven, so all four-edge support orbits are free. The failure class is translation invariant even though lexicographic arbitration itself fails to commute with translations. This follows from the forced unique added mark and the invariance of the baseline logical outcome in the relevant weight range. Both programs recover the orbit count and check optimum winding signatures independently.

8. **The graph-cover optimality claim has a precise quantifier.** Covering all possible distinct outgoing destinations is necessary and sufficient for this certificate on an otherwise unknown unobserved set. General parity- or fault-consistency constraints could rule out some completions, so the proof does not bound all information-theoretically possible query procedures. The exact search includes the shared unique minimum and detects boundary-only obstructions. The toric proof accounts for periodic wrapping at the full exchange budget and for the two mandatory endpoint sites at zero.

## Remaining editorial questions

The main outstanding scientific step is independent specialist review of the revised finite proofs and priority comparison. The strongest candidate for a further result is an adversarial lower bound for static observations when exterior completions must themselves obey the trusted physical weight promise. That would establish whether the conflict-cover optimum also solves a larger observation problem. The present paper relies only on the stated certificate family. [Readiness report](readiness.md) · [Novelty matrix](novelty.md)
