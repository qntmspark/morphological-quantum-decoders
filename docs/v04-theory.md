# Relative support and bounded recovery

Work over $\mathbb F_2$ with an undirected detector multigraph. A chain is a set of edges added by XOR. Its measured boundary $\partial E$ is incident-edge parity at each measured vertex. The linear map $\lambda$ records logical observables. Edges can have positive anisotropic weights $w_e$. Multiple distinct edges with the same endpoints remain distinct for the certificate.

## Proposition 1. The exact support criterion

Fix an allowed edge set $U$. Contract all unmeasured boundary vertices to one vertex (including edges with two unmeasured endpoints as loops). The following statements are equivalent.

1. All supported chains with the same measured boundary have the same $\lambda$.
2. Every cycle in the contracted multigraph, including loops and two-edge cycles, has $\lambda=0$.
3. On each component of the contracted support there is a vertex potential $q$ with $\lambda(uv)=q(u)\oplus q(v)$.

To see this, the difference of two chains with the same measured boundary is a cycle-space element after contraction. The parity at the contracted vertex is zero because the sum of all incidence parities is zero. Conversely any cycle-space element has empty measured boundary and can be added to every supported solution. A spanning forest defines potentials by integration along its unique paths. Each nonforest edge closes a fundamental cycle, and its label is the potential difference exactly when that cycle has zero label. The fundamental cycles generate the cycle space. If a supported chain exists with syndrome $s$, its supported logical label is the XOR of the potentials of the measured defects, with the unmeasured potential chosen to be zero.

**Recovery corollary.** If the true error and proposed recovery both lie in $U$ and have the same measured boundary, the residual is logically trivial. This conditional guarantee holds at any error weight. An observed syndrome and a certified recovery support leave the location of a hidden physical chain undetermined.

For a simply connected lift of a toric region with no wrap cycles, the potential exists. At a planar boundary a path from one condensing boundary component to another becomes a relative cycle when the unmeasured vertices are contracted. A single boundary edge can be safe while this longer support is unsafe. The archived examples exercise both cases.

## Proposition 2. Separated bounded clusters

On a closed unweighted graph, let the total error weight be at most $w$. Partition the observed defects into groups, and require all distinct groups to be at graph distance strictly greater than $2w+1$. An error component that contains a defect lies in the union $B_w(S_i)$ of radius-$w$ balls about its group's defects. Every vertex of the component has a path of at most $w$ error edges to a defect. Two such neighborhoods are disjoint and have no connecting edge by the triangle inequality. Hence each syndrome-bearing component belongs to one group. Defect-free components have zero logical label whenever $w<D_\lambda$, the minimum weight of any zero-syndrome chain with nonzero logical label.

Take an induced support containing each group's neighborhood and require Proposition 1 on each support. Recover every group inside its support. The actual components supply a feasible chain. XOR the group recoveries. Each supported residual has trivial label and so do the defect-free components. This proves the claimed correction property. A stronger trusted support bound can replace the global weight assumption. An intrinsic diameter bound $r$ for each syndrome-bearing component also bounds its radius from any one of its defects. If all defect-free errors are trivial and the separation premise holds with $r$, the same argument applies. A radius-$r$ search with a guard of radius $b$ rejects defects within graph distance $r+b$ of the proposed group. A guard is a test on measured defects.

On planar graphs apply the relative criterion to each support. Spatial separation should use measured-vertex distances without a shortcut through a virtual boundary. The grouping argument extends if the assumed localization covers boundary edges incident to the group and leaves a logically trivial zero-syndrome remainder. Connecting distant boundary-attached components by definition through a contracted vertex is unnecessary for spatial grouping.

## Proposition 3. Positive edge weights and time

For positive edge weights define $D_\lambda=\min\{w(Z):\partial Z=0,\lambda(Z)\ne0\}$. For any equal-boundary error and recovery, $w(E)+w(C)<D_\lambda$ guarantees equal logical label. Indeed $w(E\oplus C)\le w(E)+w(C)$. A minimum-weight supported recovery gives the sufficient condition $2w(E)<D_\lambda$ if its feasible set contains the true error. With weighted graph balls, a component of total cost at most $W$ lies within weighted distance $W$ of any of its defects. A gap greater than $2W+w_{\max}$ excludes adjacency between two such neighborhoods when $w_{\max}$ bounds every connecting edge cost. Equality at the distance bound can admit ambiguous recoveries. Anisotropy affects these radii and costs. The cycle criterion depends only on support and labels.

The relative certificate applies directly to graphlike spacetime edges with detector and observable signatures. For the phenomenological toric product graph, temporal edges have zero spatial logical label and mod-two spatial projection preserves that label. For circuit graphs the distance and labels must refer to the actual chosen model. Decomposing a correlated mechanism into graphlike pieces can change the set of admissible chains and its distance.

## Adaptive radii and the first nonzero power of noise

Any finite decoder that corrects all error patterns through weight $t$ has failure probability $O(p^{t+1})$ under independent Bernoulli data noise on a fixed graph. If $N_{t+1}>0$ patterns of weight $t+1$ fail, the leading coefficient is $N_{t+1}$. This follows by summing the finite weight enumerator. An adaptive policy inherits this conclusion if every commitment through weight $t$ satisfies a valid support or distance premise and the fallback corrects the remainder. Choosing the first radius with a certified path is insufficient. A short path and its complement around a torus share the same syndrome, but the complement adds one logical winding. The benchmark displays this explicitly at distances 7, 9, 11 and 15, and shows larger radii rejected when their induced support wraps.

The reproduced distance-five experiment establishes the change from $20p^2$ to $100p^3$ for the respective one-sector decoders. For v0.4 there is a sufficient condition and a structured radius study. A syndrome-only rule giving successive new enumerator orders remains open. With correlated latent noise, a long string can arise in a single elementary event. Physical edge weight alone then gives no order bound in the latent event probability.

[Exact v0.3 counts](../benchmarks/v03_exact/results.csv) · [v0.4 adversarial examples](../benchmarks/v04_theory/results.csv) · [Topological memory and statistical inference](https://arxiv.org/abs/quant-ph/0110143)
