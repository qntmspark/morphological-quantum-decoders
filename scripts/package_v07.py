"""Assemble the manuscript figures, proofs, code references and verification data."""

import argparse
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


def build(destination, compiled):
    manuscript = Path("research/v07")
    root = Path("mqd-v0.7.0-manuscript")
    files = {
        Path("START-HERE.md"): manuscript / "package-readme.md",
        manuscript / "manuscript.pdf": compiled / "manuscript.pdf",
        manuscript / "supplement.pdf": compiled / "supplement.pdf",
    }
    paths = [Path("LICENSE"), Path("requirements-reproduction.txt"),
             Path("configs/v07_validation.toml"), Path("src/mqd/observation.py"),
             *Path("research/v06").glob("*.md"), *Path("scripts").glob("v07_*.py"),
             Path("scripts/verify_v07_replay.py"), Path("scripts/package_v07.py"),
             Path("scripts/v06_independent.py"), Path("scripts/verify_v06_replay.py"),
             *Path("benchmarks/v06_locality").glob("*"), *Path("benchmarks/v07_validation").glob("*"),
             *manuscript.glob("*.md"), *manuscript.glob("*.tex"), *manuscript.glob("*.bib"),
             *manuscript.glob("figures/*.pdf")]
    files.update({path: path for path in paths if path.is_file()})
    payloads = {path:(root / path, source.read_bytes()) for path, source in files.items()}
    if len(list(manuscript.glob("figures/*.pdf"))) != 6:
        raise ValueError("expected all six manuscript figures")
    for pdf in ("manuscript.pdf", "supplement.pdf"):
        if not payloads[manuscript / pdf][1].startswith(b"%PDF-"):
            raise ValueError(f"missing or invalid compiled {pdf}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(destination, "w", compression=ZIP_DEFLATED) as output:
        for entry, contents in sorted(payloads.values()):
            item = ZipInfo(entry.as_posix())
            item.external_attr = 0o644 << 16
            output.writestr(item, contents, compress_type=ZIP_DEFLATED)
    with ZipFile(destination) as archive:
        if archive.testzip() or len(archive.namelist()) != len(files):
            raise RuntimeError("archive validation failed")
    print(f"Validated {len(files)} manuscript package files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zip", type=Path)
    parser.add_argument("compiled", type=Path)
    args = parser.parse_args()
    build(args.zip, args.compiled)
