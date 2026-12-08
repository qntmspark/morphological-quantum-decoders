# Reproduction

The [v0.7.0 release](https://github.com/qntmspark/morphological-quantum-decoders/releases/tag/v0.7.0) freezes the decoder, original fault archives, and pinned Python dependencies. The [manuscript-r1 source](https://github.com/qntmspark/morphological-quantum-decoders/tree/manuscript-r1/research/manuscript-r1) adds the exchange-cover check and revised plots. The archive retains the prior separate exact enumerations and sampled checks.

From the tagged repository root in an isolated environment:

    python -m pip install -e ".[research,test]" -c requirements-reproduction.txt
    python research/manuscript-r1/verify_exchange.py /path/to/exchange-cover.csv
    python research/manuscript-r1/generate_figures.py research/manuscript-r1/figures

Compare the new CSV with [the archived output](exchange-cover.csv). The verifier exhausts the distance-three masks and compatible syndromes, then uses binary optimization to obtain both exchange-cover minima through distance 17. It checks feasibility and matching primal and dual bounds. For original fault enumeration and dependency details, see the [v0.7 protocol](https://github.com/qntmspark/morphological-quantum-decoders/blob/v0.7.0/research/v07/reproduction.md) and [v0.6 exact census ledger](https://github.com/qntmspark/morphological-quantum-decoders/blob/v0.7.0/research/v06/ledger.md).

In the extracted journal-files directory, with a REVTeX-enabled LaTeX toolchain, compile both PDFs.

    tectonic -X compile manuscript.tex
    tectonic -X compile supplement.tex

The source also builds with a TeX Live installation of REVTeX 4.2 and a BibTeX-driven PDF build. The standalone vector PDFs are already included. Figure bytes depend on the plotting library and font environment. The final PDFs were built with Tectonic 0.17.0+20260731 and REVTeX 4.2e.

The journal files and scientific audit materials reside in separate folders. The cover letter and submission metadata are prospective and require author confirmation.
