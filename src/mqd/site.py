"""Assemble the static research laboratory from a repository checkout."""

from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from shutil import copy2, copytree

STUDIES = {
    "pilot": "toric_pilot",
    "holdout": "holdout",
    "morphology": "morphology",
    "runtime": "runtime",
    "stim_rotated": "stim_rotated",
    "online": "online",
    "clustering": "clustering",
    "v03_exact": "v03_exact",
    "v03_holdout": "v03_holdout",
    "v03_atlas": "v03_atlas",
    "v03_profile": "v03_profile",
    "v03_detectors": "v03_detectors",
    "v04_confidence": "v04_confidence",
    "v04_stream": "v04_stream",
    "v04_atlas": "v04_atlas",
    "v04_beliefs": "v04_beliefs",
    "v04_figures": "v04_figures",
    "v04_theory": "v04_theory",
    "v05_oracle": "v05_oracle",
    "v05_exact": "v05_exact",
    "v05_risk": "v05_risk",
    "v05_temporal": "v05_temporal",
    "v05_figures": "v05_figures",
    "v06_locality": "v06_locality",
    "v07_validation": "v07_validation",
}


def build_site(repo: Path, destination: Path) -> Path:
    repo, destination = repo.resolve(), destination.resolve()
    public = repo / "web"
    if not (public / "index.html").is_file():
        raise ValueError("building the laboratory requires a repository checkout")
    if destination.is_relative_to(public):
        raise ValueError("the output folder must be outside the web source folder")
    destination.mkdir(parents=True, exist_ok=True)
    for filename in (
        "index.html","style.css","app.mjs","lab.mjs","engine.mjs","worker.mjs","wave.mjs",
        "research-v03.mjs","research-v04.mjs","research-v05.mjs","research-v06.mjs","research-v07.mjs",
        "ambiguity-figures.mjs",
    ):
        copy2(public / filename, destination / filename)
    for name, directory in STUDIES.items():
        copytree(repo / "benchmarks" / directory, destination / "data" / name, dirs_exist_ok=True)
    # Preserve the manifest bytes and their archived CSV hashes.
    (destination / ".nojekyll").touch()
    return destination


def serve_site(directory: Path, port: int) -> None:
    handler = partial(SimpleHTTPRequestHandler, directory=str(directory))
    with ThreadingHTTPServer(("127.0.0.1", port), handler) as server:
        print(f"Laboratory at http://127.0.0.1:{server.server_port}/", flush=True)
        server.serve_forever()
