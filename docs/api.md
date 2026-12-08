# Python API

Use `mqd.codes`, `mqd.noise`, `mqd.decoders`, `mqd.dynamics`, `mqd.recovery` and `mqd.online` as the public import paths. The project is pre-1.0. Use a versioned release for downstream reproducibility.

## Decode one seeded batch

```python
import numpy as np

from mqd.codes import toric_code
from mqd.decoders import MatchingDecoder
from mqd.noise import PauliNoise

code = toric_code(5)
graph = code.x
noise = PauliNoise((1.0, 0.0, 0.0))
errors, _ = noise.sample(np.random.default_rng(420), 0.06, (64, code.qubits))
syndrome = graph.syndrome(errors)

decoder = MatchingDecoder(graph, np.full(code.qubits, 0.06))
correction = decoder.decode(syndrome).corrections
residual = errors ^ correction
assert not graph.syndrome(residual).any()
print(graph.observable_parities(residual).any(axis=1).sum())
```

Decoders accept Boolean batches of shape `(shots, graph.nodes)`. Their correction has shape `(shots, len(graph.edges))`. A hybrid may also return a Boolean fallback mask. When the residual still has a syndrome, its cut parities are not a logical-class measurement.

## Swap a field or a recovery policy

```python
from mqd.decoders import DiffusionRule, ResidualMatching
from mqd.dynamics import GrayScott
from mqd.recovery import FieldToricDecoder, SoftFieldMatching, trace_local

model = GrayScott(steps=6)
schedule = DiffusionRule(steps=6, cycles=3)
local = FieldToricDecoder(code.distance, code.toric_edge_orders[0], model, schedule)
frames = trace_local(local, syndrome[0])
hybrid = ResidualMatching(graph, local, decoder)
soft = SoftFieldMatching(graph, code.distance, 0.06, model, strength=0.35)
```

A `SyndromeField` receives binary-valued sources in a floating-point array ending in two periodic spatial axes. It returns a finite scalar potential of that shape. The fixed update rule turns a potential into legal edge moves. `SoftFieldMatching` changes global edge costs without applying local corrections first. Its potential is a score learned from the measured syndrome only.

`SyndromeMemory.advance(measured)` consumes a single Boolean batch in temporal order. Apply the returned chain to the physical state or Pauli frame, then call it again once the next measurement is available. In the archived online trial, a final perfect readout is followed by MWPM.

`mqd.clustering.ClusterGrowth(graph)` is a toric reference that grows unweighted half edges around odd components, merges them with union–find and peels a spanning forest. The reference sweeps all graph edges per growth tick.

## Commands and artifacts

`mqd run` accepts the TOML grid described in the [v0.1 design](design.md). `mqd atlas` uses [the atlas configuration](../configs/atlas.toml). `mqd lab` copies the static browser source and archived data into a self-contained folder. The lab command runs from a checkout with those assets available.

The [report](research-report.md) identifies each archived result and distinguishes statistical rates, local resource bounds and observed time.

## Tagged recovery and decision traces

```python
from mqd.wave import TaggedDecoder
from mqd.fast_wave import FastToricTagged

tagged = TaggedDecoder(graph, radius=2)
decisions, arrivals = tagged.decisions(syndrome[0])
guarded = tagged.decode(syndrome).corrections
same_policy = FastToricTagged(code).decode(syndrome).corrections
np.testing.assert_array_equal(guarded, same_policy)
```

The first-arrival predecessor DAG is recorded per origin. `Decision` reports the proposed alternatives, selected edges, and reason for rejection. `mqd.excitation.ExcitableTaggedDecoder` couples the same recovery policy to an experimental matched field treatment. `mqd.detectors.DetectorWavePredecoder` accepts a PyMatching DEM graph and runs an offline comparison with a direct-boundary guard. The [certificate proof](v03-topology.md) states what these checks establish.

## Correlated confidence and causal windows

Install the research extra for SciPy and Stim. `mqd.correlated.controlled_strings(code, marginal, length=3)` creates the matched-marginal X-noise object. Use its `sample(rng, shots)` to produce a boolean edge array and `exact_marginals()` to inspect the design. Pass the resulting model and the sector graph to `GeneratorMatching` for a graphlike known-noise reference. `predict(syndromes)` returns per-shot logical parity and `verify(syndromes, predictions)` replays its selected mechanisms.

Build `mqd.confidence.PatchPosterior.build(graph, model, edge)` once per queried edge and pass complete measured syndrome rows to `infer`. It indexes only the observed detector subset and returns the probability of that physical edge. `mqd.envelope.adaptive_envelope` returns a correction, attempted support, radius and reason. Its support certificate is conditional on physical error support.

For toric phenomenological increments use `mqd.streaming.RollingDecoder(graph, p, q, shots, lag=3)`. Call `observe(row)` on bool arrays of shape `(shots, detectors)`. The optional returned commit has the retired time, arrival, data edges and forward measurement flips. Only after acquisition call `finalize(perfect_increment)` for logical parity. For a static Stim matching graph, `mqd.circuit_stream.CircuitRolling` declares the successive detector index groups; pass each measured slice to `observe` and use `finalize()` after the scheduled rows. The latter takes no extra readout. [Reproduction ledger](v04-ledger.md)

## Homology probabilities and exchange guards

Install the research extra. `mqd.ambiguity.incidence` extracts the measured parity matrix, and `affine_ambiguity(observation,logical)` returns the rank of the observation, its affine fiber dimension and the dimension of the possible cut signatures. Restrict the rows for a local observation, or both matrices' columns when the allowed error support is known.

```python
import numpy as np
from mqd.ambiguity import HomologyPosterior
from mqd.codes import toric_code
from mqd.correlated import ParityNoise

code = toric_code(3)
noise = ParityNoise(np.full(code.qubits, 0.055), ())
posterior = HomologyPosterior.build(code.x, noise, sites=(0, 1))
logical_mass = posterior.distribution(np.array([True, True]))
```

The distribution uses raw cut coordinates in little-endian index order. For one fixed full syndrome, XOR each index with the reference chain's cut label to express the class relative to that chain. `build` with no sites argument keeps the full detector vector. Pass that table plus a complete fallback label array to `commitment_risk`. For each measured syndrome use `mqd.ambiguity.bit_labels` to index the fallback array. Supply boolean observation masks and values on the full detector grid. The oracle rejects an unrepresented fallback prediction for a reachable or shifted syndrome. It is an offline reference limited by the projected bit budget.

Build `mqd.commitment.ExchangeGuard` with positive physical edge costs and an integer guard radius on a closed measured graph. Supply one syndrome row and proposed edge index per query to `accepts`. The check uses the observed pair, empty guard, worst-case exchange margin and all-shortest-path support class. Its minimum-cost guarantee requires the same costs in the reference fallback. Apply a relative support certificate directly when studying boundaries. [Theory](../research/v05/theory.md) · [Oracle and guard benchmarks](../benchmarks/v05_oracle/)

## Guarded adjacent commitments

Install the research extra for the graph-distance routines. `mqd.locality.GuardedPairs.build(graph, radius)` prepares a hop-radius guard on a closed measured graph. Pass Boolean syndrome rows to `predecode(rows, schedule, cap)`. Schedules are `single`, `simultaneous`, and `sequential`. The result is a batch of partial physical chains. XOR its syndrome from the measured rows, decode the residual with the original matcher, and XOR the resulting chain with the selected local edges.

The exact minimum failing order over legal fixed-radius schedules under the cap is `mqd.locality.worst_fault_order(distance, radius, cap)` for odd, uniform square tori. This is a code-capacity result.

`CompletionMetric.build(graph, costs)` accepts positive costs and optional reusable relative boundaries. `certifies(edge, observed, occupied, budget)` computes a sufficient budget certificate using a partial detector mask. The numerical budget must bound the residual matching optimum. The result can preserve cost while allowing different equal-cost logical classes outside the distance guarantee. [Proofs and assumptions](../research/v06/theory.md)

`mqd.observation.optimize_observations(metric, edge, budget)` returns the smallest static mask in the outgoing-cost certificate family, including the candidate endpoints. The proposal passes when those endpoints are occupied and every other returned site is empty. A `None` result identifies an unavoidable two-boundary conflict for this test. `mqd.observation.toric_masks(distance, budget)` returns the symmetric, single-ball, and optimized site lists for the horizontal canonical adjacent pair. For arbitrary syndromes on the uniform torus, use the exchange budget equal to the distance. [Observation proof](../research/v07/supplement.tex)
