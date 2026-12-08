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
