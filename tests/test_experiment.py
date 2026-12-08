from dataclasses import replace
import json

import pytest

from mqd.config import Experiment, load_config
from mqd.experiment import run, wilson


def test_fixed_seed_paired_counts_and_manifest(tmp_path):
    cfg = Experiment("toric", (5,), (0, 0.07), 100, 781, ("mwpm", "adjacent", "diffusion_mwpm"))
    a = run(cfg, tmp_path / "a")
    b = run(replace(cfg, decoders=cfg.decoders[::-1]), tmp_path / "b")
    for row in (*a, *b):
        row.pop("decode_us_per_shot")
        assert row["syndrome_failures"] == 0 or row["decoder"] == "adjacent"
        assert row["failure_rate"] == (row["logical_failures"] + row["syndrome_failures"]) / row["shots"]
        assert row["failure_rate"] == 0 or row["data_p"] > 0
    key = lambda row: (row["distance"], row["data_p"], row["decoder"])
    assert sorted(a, key=key) == sorted(b, key=key)
    assert json.loads((tmp_path / "a" / "manifest.json").read_text())["config"]["seed"] == 781
    with pytest.raises(FileExistsError):
        run(cfg, tmp_path / "a")


def test_confidence_interval_boundaries_and_invalid_config(tmp_path):
    assert wilson(0, 100)[0] == 0
    assert 0.03 < wilson(0, 100)[1] < 0.04
    assert wilson(100, 100)[1] == 1
    config = tmp_path / "bad.toml"
    config.write_text('geometry = "planar"\ndistances = [3]\nprobabilities = [0.03]\n'
                      'shots = 2\nseed = 3\ndecoders = ["mwpm", "diffusion"]\n')
    with pytest.raises(ValueError, match="only toric"):
        load_config(config)
