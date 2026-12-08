# Logical failure and the recovery certificate

## The distance-five orbit

Use the X-sector toric graph, with horizontal edges numbered row by row before vertical edges. Two disjoint, nonadjacent faulty edges on one five-edge periodic line produce four defects along a path of three successive edges. The endpoints of each faulty edge form the two original adjacent pairs. The central edge connects the two inner defects. If it is processed first, the old adjacent pass removes the inner defects and the remaining pair admits a two-edge path around the seam. Following the original three-edge segment would be longer. The old diffusion stage either closes the two-edge complement or leaves it to matching. The combined recovery chain differs from the physical two-edge error by all five edges on the line.

For the original color schedule along either axis the phases are $(0,1,0,1,2)$. In the four-vertex pattern, the middle edge wins precisely when its phase is smaller than both of the neighboring faulty edges' phases. There are two such placements per line and ten lines. The 20 failing patterns are a subset of one 50-element orbit under translations, rotations and reflections. Reversing the phase list for the adjacent hybrid leaves 20 failures and changes every failing configuration. Thus the orbit describes the geometry, and the schedule selects which placements fail. The complete enumeration and phase predicate are checked by the [case generator](../scripts/v03_exact.py). The [witness archive](../benchmarks/v03_exact/cases.json) records edge chains and winding cuts.

The distance-five weight-two errors in other arrangements do not contribute a logical failure in the original tested hybrids. A mixed-orientation detour cannot be a length-five single-axis winding cycle. If the old adjacent pass makes a wrong middle pairing, choosing the best completion gives a final residual of at most six edges. At distance seven and above this bound is below the code distance. This argument concerns the adjacent-plus-matching policy on two faults. The diffusive variant was checked independently at distances five, seven and nine.

More generally, set $d=2w+1$. Put faults on line positions $1,3,\ldots,2w-1$. The interior bridges have the first phase and erase the inner defects. The two exterior defects are then joined across the periodic seam by the two-edge complement. The resulting residual is the entire line. This explicit family is tested in both axes through distance 25. The challenge grows with the weight of the connected pattern, even though the defect coupling remains nearest-neighbor.

## Low-noise expansion

For independent X flips on the 50 qubits of the distance-five torus, a deterministic decoder with $A_w$ failing patterns of weight $w$ has

$$
P_\mathrm L(p)=\sum_w A_w p^w(1-p)^{50-w}.
$$

The original tested hybrids have $A_0=A_1=0$, $A_2=20$ and $A_3=1440$. Consequently, their expansion starts at $20p^2+480p^3+O(p^4)$. The certified hybrid has $A_0=A_1=A_2=0$ and $A_3=100$, giving $100p^3+O(p^4)$. MWPM has the same first nonzero coefficient in these enumerations. At weight three, a minimum correction of at most three edges and the sampled error can differ by a nontrivial cycle only when that cycle contains five collinear edges. Three faults must be on that line. There are ten lines and $\binom53$ such faults per line. These coefficients apply to this fixed distance, sector, noise model and rule. The standalone certified rule has unresolved cases at weight three, so its total failure also includes those cases.

## Certificate and exact low-weight guarantee

A front carries its source ID, first-arrival tick and the predecessor edges that realize that arrival. For a connected component in the distance-one defect graph, the certified policy enumerates every adjacent perfect pairing when the component has size two or four. It considers a distance-two path separately only between isolated reciprocal partners with no other source at that distance. An optional buffer defers a component when another source is within the configured radius. All proposed recoveries are formed as binary edge chains.

Let $U$ be the union of candidate support edges and $\lambda_e$ the vector of logical-cut bits on edge $e$. The certificate seeks a vertex labeling $q$ satisfying $\lambda_{uv}=q_u\oplus q_v$ on every edge of $U$. A cycle with nonzero mask obstructs this labeling. Conversely, if every cycle has zero mask, labels obtained from a spanning tree agree on every remaining edge, giving the labeling. On a certified support, every chain with boundary $S$ has the same cut parity $\bigoplus_{v\in S}q_v$, since internal vertex terms cancel. This tests homology in the support. It allows a seam crossing and rejects a winding cycle.

The certificate compares the candidate chains with each other. Correct recovery of a hidden physical error also requires an assumption about its class. A one-edge fault and its four-edge complement have the same distance-five syndrome while lying in different classes. The regression test verifies that the decoder receives identical input, returns identical output and succeeds on only one of those hidden errors.

A sufficient condition for this toric policy is **at most two physical faults with perfect syndrome at distance at least five**, in one CSS sector:

1. With no defects, the error is a closed chain of weight below distance.
2. With two defects, a shortest path of length at most two exists. Both endpoints choose each other. Every shortest candidate has the same boundary, and the union contains no nontrivial cycle because each possible closed difference has weight at most four.
3. With four defects, the two original edges form a perfect pairing entirely within the distance-one components. Thus those components are even and have size at most four. The graph on four vertices contains at most a contractible four-cycle in a toric grid of distance at least five. Any perfect pairing uses two edges. The XOR with the true two-edge error is closed and below distance.

The argument permits ambiguity between equal-cost local paths without confusing it with evidence for the hidden error class. Wider regions, boundary graphs and weighted detector graphs require separate assumptions and are outside this guarantee.
