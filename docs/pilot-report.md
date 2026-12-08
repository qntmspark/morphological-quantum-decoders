# Pilot results

The fixed-depth diffusion rule cleared more syndromes than adjacent-pair cancellation. Its residual-matching hybrid performed worse than plain matching on logical failure at 14 of 15 tested cells and tied it at the remaining cell. The adjacent-pair hybrid also performed worse at 14 cells and tied at the remaining one.

## Perfect-syndrome toric study

The pilot used distances 5, 9 and 13, bit-flip probabilities from 2% to 10% in steps of two percentage points, and 4,000 paired shots at each distance and probability. This yields 60,000 physical shots shared across five decoders. Diffusion used three update cycles and four field iterations per cycle, with a 51-pass upper bound for the local stage at these odd distances.

At distance 13 and 6% data noise:

| Decoder | Syndrome failures | Logical failures after clearance | Total failure | Shots using fallback |
| --- | ---: | ---: | ---: | ---: |
| MWPM | 0 | 31 | 0.775% | — |
| Adjacent CA | 3,950 | 0 | 98.750% | — |
| Diffusion | 3,183 | 7 | 79.750% | — |
| Adjacent CA + MWPM | 0 | 266 | 6.650% | 98.750% |
| Diffusion + MWPM | 0 | 399 | 9.975% | 79.575% |

Diffusion removed 19.175 percentage points of fallback use relative to adjacent-pair cancellation. Against plain MWPM, the diffusion hybrid failed on 379 shots that MWPM recovered and recovered 11 shots that MWPM missed, yielding a paired excess of 9.200 percentage points. The pointwise 95% Wilson intervals for logical failure are 0.547%–1.098% for MWPM and 9.084%–10.942% for the diffusion hybrid. Standalone diffusion's large uncleared fraction dominates its total failure. A small logical-failure count among all shots can therefore coexist with poor decoding.

The fixed schedule and early local edge choices can alter the logical class chosen by the final correction even when matching clears every remaining detector. Under this pilot's parameters, local preprocessing reduced some global calls at the cost of more logical failures. The batched Python implementation also spent more time per shot on diffusion and its hybrid than on MWPM in the selected cell. The timing includes both CSS sectors and describes this CPU implementation. The CSV includes timings across the distance and probability grid.

Disabling diffusion reproduced the adjacent control's recorded counts and correction weight in all 15 cells, both standalone and with fallback. At distance 13 and 2% noise, all three complete decoders observed zero failures in 4,000 shots, with a pointwise 95% Wilson upper bound of about 0.096%. The finite grid, fixed update budget and limited number of rare failures support a pilot comparison. A threshold estimate requires a separate scaling study.

![Toric pilot comparison](../benchmarks/toric_pilot/toric_comparison.png)

Panel A shows pointwise 95% Wilson intervals. Panel B shows the residual-syndrome fraction, which is also the matching fallback fraction for the corresponding hybrid. Each point uses 4,000 paired physical shots. The [vector figure](../benchmarks/toric_pilot/toric_comparison.svg) can be exported for further editing.

## Repeated-readout planar check

The planar test used MWPM, unrotated distances 3, 5 and 7, five noisy readouts and a perfect terminal readout. It ran 2,000 shots per cell over data probabilities of 0% and 4% and measurement probabilities of 0% and 2%. All tested corrections cleared the detector syndrome. At distance 7 with 4% depolarizing data faults, the observed logical failure rates were 1.30% with perfect readout and 5.40% with 2% measurement flips. With zero data errors, neither measurement condition produced observed logical failures. This checks the repeated-round path and provides no comparison of temporal morphology.

The [toric results](../benchmarks/toric_pilot/results.csv), [ablation results](../benchmarks/toric_no_diffusion/results.csv) and [planar results](../benchmarks/planar_smoke/results.csv) preserve the full pilot. Regenerate the selected toric table and check the ablation from the repository root with:

```sh
python scripts/summarize_pilot.py benchmarks/toric_pilot benchmarks/toric_no_diffusion
```
