"""Verify stable v0.5 outputs after rerunning the independent experiment scripts."""

import argparse
from pathlib import Path

from verify_v04_replay import verify

MANIFEST = {
    "v05_oracle": ("oracle.csv","locality.csv","exchange_atlas.csv","posterior.json",
                   "witnesses.json","guard-witnesses.json"),
    "v05_exact": ("physical.csv","orbits.csv","leading_mwpm.csv","latent.csv"),
    "v05_risk": ("config.toml","primary.json","risk.csv","scores.csv","reliability.csv",
                 "edge_audit.csv","calibration.csv","adversarial.csv"),
    "v05_temporal": ("results.csv",),
    "v05_figures": ("ambiguity.svg","ambiguity.png","evidence.svg","evidence.png"),
}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("replay",type=Path)
    args = parser.parse_args()
    verify(args.archive,args.replay,MANIFEST)
