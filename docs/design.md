# Technical design

## Geometry and scoring

A CSS code is represented by two decoding graphs with common physical-qubit indices. Sector X uses the endpoints of an X fault on Z checks, and sector Z uses the endpoints of a Z fault on X checks. The toric implementation uses a periodic square grid and its dual, with two binary winding cuts per sector. The planar implementation uses an unrotated square patch with d² + (d−1)² qubits, two absorbing spatial boundaries per sector and one relative-homology cut per sector. Either spatial boundary can absorb a detection event. The per-edge logical mask preserves which boundary a selected edge reaches.

Each binary edge chain maps to its syndrome by summing incident edge bits modulo two. For the sampled error E and decoder correction C, the residual is E ⊕ C. Score a shot in this order.

1. If any residual detector remains in either sector, count a syndrome failure.
2. If the residual detectors all vanish and any residual cut parity is odd, count a logical failure.
3. Otherwise, count a success.

For R repeated rounds, the reference initial measurement is perfect and known. Each noisy measurement follows one data-error interval. The Rth noisy readout is followed immediately by a perfect terminal readout of the same data state. Take the XOR of successive readouts. A data fault contributes the spatial incidence in its own detector layer. A measurement fault contributes two same-position detectors in adjacent layers. Temporal edges carry no logical mask, and a spatial edge has the same mask at every time. The terminal readout closes measurement trajectories without introducing a final data-error interval.

Each shot draws one categorical Pauli per physical qubit per interval. A Y draw simultaneously activates both sector bits. Measurement flips are independent by check, time and sector. MWPM uses log((1−pₑ)/pₑ) costs for each sector marginal and each temporal edge. Zero-probability edges receive a finite cost larger than any correction using only positive-probability edges. Independent decoding of the two sectors gives a sectorwise baseline under depolarization and bias. Cross-sector correlations from Y errors are present in the sampled trials.

## Local rules

The adjacent-pair control visits a fixed edge-color schedule and flips an edge exactly when both endpoint defects are present. Each layer is a matching of disjoint edges. The square torus uses two phases per axis for even d and three for odd d, with a fixed seam for the odd case. New adjacent pairs can arise only after movement.

The diffusion decoder begins with that same sweep. With occupancy s at the start of a cycle, it resets scalar field u to zero and takes K synchronous steps,

```text
u_next = s + retention × ((1 − diffusion) × u + diffusion × mean_four_neighbors(u))
```

A defect proposes a hop toward the empty neighbor with the highest field if that value exceeds the second best by the configured margin. Ties stay put. An empty site accepts one proposal according to the fixed east, west, south, north order. Proposals use the occupancy at the start of the move phase. A hop toggles its physical edge, then the next adjacent sweep can annihilate defects. At zero diffusion every empty neighbor sees zero source, so the first adjacent sweep exactly determines the output.

The field is linear and damped, with thresholding in the move rule. Each cell stores a constant number of values and uses only nearest-neighbor data within each stencil pass. With C edge-color phases and M cycles, the reported conservative pass bound is C + M(C + K + 5), including one proposal pass and up to four arbitration passes per cycle. The NumPy implementation emulates these synchronized layers on a conventional CPU. The schedule can break rotation and translation symmetries, so locality does not imply symmetry. The pilots hold the budget fixed at 51 passes on odd distances. This budget can leave well-separated defects unresolved. It sets a practical limit on what finite-size curves under this exact rule can establish.

## Comparisons and statistical protocol

The matching baseline returns a complete binary correction through PyMatching, which lets the evaluator independently validate syndrome clearance. Every hybrid adds the local correction to the matching correction on the residual. It invokes matching only when defects remain. The local-plus-matching combination still uses a global solve on those shots. Its fallback fraction measures how often the global call occurs. Runtime captures the cost of both stages.

Each grid cell uses a fixed shot count and a PCG64 stream derived from the configured seed and physical cell parameters. The stream is independent of decoder order, and each candidate sees exactly the same draws as MWPM. The zero-diffusion run shares the pilot's physical draws. Preserve batch size when reproducing repeated-round draws, since sampling data and the two sets of measurement flips interleaves across batches. The runner warms each decoder, rotates timing order across batches, and records results and run parameters in a new directory.

Pointwise Wilson intervals describe binomial sampling uncertainty, including zero observed events. The paired discordant counts report the direction and size of disagreements. A future confirmatory comparison will use an independent holdout seed and paired inference with a prespecified primary endpoint. The pilot uses no adaptive stopping or parameter search.

NumPy suffices for parity, sampling and stencil operations. PyMatching supplies the standard minimum-weight comparator directly. The measured batched implementation cost and the algorithm's communication depth represent separate resource measures. A future accelerator or parallel implementation should reproduce the correction and resource tests before claiming lower latency.
