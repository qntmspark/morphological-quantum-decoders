"""Build the journal-source and author-review archive after compiling with REVTeX."""

import argparse
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

REVIEW_FILES = (
    "mathematical-audit.md", "novelty-assessment.md", "reproduction.md",
    "author-confirmation.md", "submission-metadata.md", "cover-letter.md",
    "exchange-cover.csv", "verify_exchange.py", "generate_figures.py",
)
START = """# Morphological Quantum Decoders manuscript revision

Open the [manuscript](journal-files/manuscript.pdf) and
[supplement](journal-files/supplement.pdf) in journal-files. That folder also
contains the two REVTeX sources, bibliography, and six vector figures.

The author-review folder holds the
[mathematical audit](author-review/mathematical-audit.md),
[novelty assessment](author-review/novelty-assessment.md),
[reproduction instructions](author-review/reproduction.md), and
[confirmation checklist](author-review/author-confirmation.md).
The [cover letter](author-review/cover-letter.md) and
[submission metadata](author-review/submission-metadata.md) are prospective.
The existing v0.7.0 research archive remains the code and numerical-data
reference. The author fields require confirmation before any submission.
"""


def build(output, compiled):
    source = Path(__file__).resolve().parent
    journal = Path("journal-files")
    review = Path("author-review")
    files = {journal/name:source/name for name in ("manuscript.tex","supplement.tex","references.bib")}
    files.update({journal/name:compiled/name for name in ("manuscript.pdf","supplement.pdf","manuscript.bbl")})
    figures = sorted((source/"figures").glob("*.pdf"))
    if len(figures) != 6:
        raise ValueError("expected six vector figures")
    files.update({journal/"figures"/path.name:path for path in figures})
    files.update({review/name:source/name for name in REVIEW_FILES})
    output.parent.mkdir(parents=True, exist_ok=True)
    payload = {relative.as_posix():path.read_bytes() for relative,path in files.items()}
    payload["START-HERE.md"] = START.encode("utf-8")
    with ZipFile(output,"w") as archive:
        for name,data in sorted(payload.items()):
            info = ZipInfo(name)
            info.external_attr = 0o644 << 16
            archive.writestr(info,data,compress_type=ZIP_DEFLATED)
    with ZipFile(output) as archive:
        assert archive.testzip() is None and set(archive.namelist()) == set(payload)
        for name in ("journal-files/manuscript.pdf","journal-files/supplement.pdf"):
            assert archive.read(name).startswith(b"%PDF-")
    print(f"Verified {len(payload)} ZIP members")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("compiled",type=Path)
    options = parser.parse_args()
    build(options.output,options.compiled)
