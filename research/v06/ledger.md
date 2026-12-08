# v0.6 reproduction ledger

Run from a repository checkout in an isolated Python environment. Archived scientific outputs are deterministic under the versions in [the reproduction constraints](../../requirements-reproduction.txt). The figure also depends on Matplotlib's font environment.

```sh
python -m pip install -e ".[research,test,browser]" -c requirements-reproduction.txt
python scripts/v06_locality.py runs/v06_locality
python scripts/v06_independent.py runs/v06_locality/independent.json
python scripts/v06_independent.py runs/v06_locality/independent_leading.json --leading
python scripts/v06_locality.py runs/v06_locality --leading
python scripts/v06_atlas.py runs/v06_locality
python scripts/v06_figure.py runs/v06_locality
python scripts/verify_v06_replay.py benchmarks/v06_locality runs/v06_locality
python -m pytest -q
node --test web/tests.mjs
mqd lab dist/lab --serve
```

The stand-alone verifier directly constructs periodic edges, syndrome bits and logical cuts, and solves minimum matching by enumerating pairings with a memoized parity result. It requires only Python's standard library. The repository version uses vectorized candidate selection and independent PyMatching chain completion. The d=7 higher-order census uses translation orbit reduction and verifies the size of the covered fault space. For the supplied rows at d=5 and d=7, the exact unguarded lexicographic counts are compared to a separately specified endpoint arbitration. The independent JSON tracks whether a different globally optimal suffix could affect the failure count.

The atlas records computed syndrome trajectories and continuation chains for each witness under each guard. The formula table distinguishes limits over all legal commitments from mandatory one-commit counts under the ascending order. Figure panel C counts using the mandatory one-commit schedule and compares it with direct MWPM. The tested simultaneous and sequential schedules give the same numbers in that particular weight-four census. [Data and replay fixtures](../../benchmarks/v06_locality/) · [Publication figure](../../benchmarks/v06_locality/locality-bound.svg)
