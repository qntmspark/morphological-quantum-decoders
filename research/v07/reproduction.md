# Reproduction and data availability

All scientific code and data are preserved in the versioned [repository](https://github.com/qntmspark/morphological-quantum-decoders). The exact v0.7 experiments use [the validation config](../../configs/v07_validation.toml), the [dependency constraints](../../requirements-reproduction.txt), and CPython 3.12 for the release run. The automated package checks also cover Python 3.11. The manuscript was assembled with Tectonic 0.17 and REVTeX 4.2e; vector figures use the pinned Matplotlib build and its bundled DejaVu Sans.

Run from a checkout with an isolated Python environment.

    python -m pip install -e ".[research,test,browser]" -c requirements-reproduction.txt
    python scripts/v07_observation.py runs/v07_validation
    python scripts/v07_schedules.py runs/v07_validation
    python scripts/verify_v07_replay.py benchmarks/v07_validation runs/v07_validation
    python scripts/v07_figures.py research/v07/figures
    python -m pytest -q
    node --test web/tests.mjs
    mqd lab dist/lab --serve

The [v0.6 ledger](../v06/ledger.md) gives the full low-weight and distance-seven weight-four commands. Both independent runs preserve the exact tie diagnostic. The v0.7 seeded schedules are sampled, the arm-pair loop is exhaustive within its proved structured class, and the masks are checked for every budget from zero through the code distance for all odd distances 3–33.

Run these commands from this manuscript directory to produce the two PDFs.

    tectonic -X compile manuscript.tex
    tectonic -X compile supplement.tex

A TeX Live installation with REVTeX and BibTeX can instead run latexmk with its usual PDF mode. Six standalone PDFs are generated from plotted coordinates, archived witnesses, enumerated coefficients, or the analytical order formula. Figure bytes can depend on the installed font and Matplotlib versions.

## Raw data

| File | Contents |
| --- | --- |
| [Observation counts](../../benchmarks/v07_validation/observation.csv) | All 304 cells, exact conflict counts, three mask sizes and the 18 independently solved mixed-integer optima. |
| [Canonical masks](../../benchmarks/v07_validation/masks.json) | Verified row-major site indices used by the observation explorer. |
| [Weighted cases](../../benchmarks/v07_validation/weighted.json) | Distances, budgets, boundary costs, and brute-force optimum observations for 259 fixtures. Null cost means no path. |
| [Schedule replays](../../benchmarks/v07_validation/schedules.json) | Physical supports, prefixes, complete winding traces for the attaining cases, and 4,800 seeded schedule samples. Null optimum windings mean recursive checking was skipped above 12 residual defects. |
| [Structured leading check](../../benchmarks/v07_validation/leading_structured.json) | The 14 distance-eleven added supports at one mark, with their horizontal or vertical winding signatures. The total across marks uses the proven uniqueness. |
| [v0.6 original censuses](../../benchmarks/v06_locality/) | Historical raw counts and the exact 3,612,280-configuration weight-four check. |
