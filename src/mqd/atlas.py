"""Sample autonomous morphology and syndrome-coupled decoding on the same parameter grid."""

import csv
from itertools import product
import json
from pathlib import Path
import tomllib

from matplotlib.colors import LinearSegmentedColormap
import matplotlib.image as image
import numpy as np
from scipy import ndimage

from mqd.codes import toric_code
from mqd.decoders import DiffusionRule, MatchingDecoder, ResidualMatching
from mqd.dynamics import FitzHughNagumo, GrayScott
from mqd.recovery import FieldToricDecoder

PALETTE = LinearSegmentedColormap.from_list("mqd", ["#110d24", "#351b66", "#8c347d", "#e46953", "#fcbc63", "#fff0b1"])


def descriptors(field, earlier):
    fluctuation = field - field.mean()
    power = abs(np.fft.fft2(fluctuation)) ** 2
    power[0, 0] = 0
    frequencies = np.fft.fftfreq(field.shape[0])
    kr = np.hypot(frequencies[:, None], frequencies[None, :])
    total = power.sum()
    variance = float(fluctuation.std())
    if variance < 1e-5:
        entropy, wavelength = 0.0, None
    else:
        mass = power[power > 0] / total
        entropy = float(-(mass * np.log(mass)).sum() / np.log(field.size - 1))
        wavelength = float(total / (kr * power).sum())
    # This image descriptor uses a sliced grid, so components crossing seams can be split.
    count = int(ndimage.label(field > float(field.mean() + variance))[1]) if variance >= 1e-5 else 0
    temporal_rms = float(np.sqrt(np.mean((field - earlier)**2)))
    regime = "Near uniform" if variance < 1e-5 else (
        "Many domains" if count >= 15 else "Few domains"
    )
    return {"std": variance, "spectral_entropy": entropy, "wavelength": wavelength,
            "components": count, "temporal_rms_64": temporal_rms, "regime": regime}


def autonomous(model, size, steps, seed):
    rng = np.random.default_rng(seed)
    u, v = np.ones((size, size)), np.zeros((size, size))
    mid, patch = size//2, size//12
    target = (slice(mid - patch, mid + patch),) * 2
    u[target] = 0.46 + 0.08 * rng.random(u[target].shape)
    v[target] = 0.22 + 0.06 * rng.random(v[target].shape)
    frames = []
    earlier = v.copy()
    for i in range(steps + 1):
        if i >= steps - 64 and (i - (steps - 64)) % 8 == 0:
            frames.append(v.copy())
        if i == steps - 64:
            earlier = v.copy()
        if i == steps:
            break
        u, v = model.step(u, v)
    if not np.isfinite(v).all():
        raise FloatingPointError("Gray–Scott integration became non-finite")
    return v, earlier, frames


def spiral(size):
    # A broken front with an excitation above a transient inhibitor strip.
    a = np.arange(size) - size // 2
    x, y = np.meshgrid(a, a)
    model = FitzHughNagumo(diffusion=0.85, epsilon=0.04)
    u = np.full((size, size), -1.1994)
    v = np.full_like(u, (-1.1994 + model.a) / model.b)
    u[(abs(x) < 5) & (y > 0)] = 1.8
    v[(x > 5) & (x < 30) & (y > 0)] = 1.3
    frames = []
    for i in range(601):
        u, v = model.step(u, v)
        if i >= 536 and (i - 536) % 8 == 0:
            frames.append(u.copy())
    return frames


def pack(frames, minimum, maximum):
    return [
        np.rint(np.clip((frame[::2, ::2] - minimum) / (maximum - minimum), 0, 1) * 255)
        .astype(np.uint8).ravel().tolist()
        for frame in frames
    ]


def sample(cfg, destination):
    d, p = cfg["syndrome_distance"], cfg["syndrome_data_p"]
    size, steps, seed = cfg["size"], cfg["steps"], cfg["seed"]
    code = toric_code(d)
    graph, order = code.x, code.toric_edge_orders[0]
    reference = MatchingDecoder(graph, np.full(code.qubits, p))
    rng = np.random.default_rng(seed + 2)
    errors = rng.random((cfg["syndrome_shots"], code.qubits)) < p
    syndromes = graph.syndrome(errors)
    baseline = graph.observable_parities(errors ^ reference.decode(syndromes).corrections).any(axis=1)
    records = []
    hero = []
    hero_cells = {(2, 2): "Autocatalytic network", (1, 2): "Localized concentrations",
                  (3, 3): "Coupled filaments"}
    for (i, feed), (j, kill) in product(enumerate(cfg["feeds"]), enumerate(cfg["kills"])):
        model = GrayScott(feed=feed, kill=kill, steps=cfg["syndrome_steps"])
        field, earlier, frames = autonomous(model, size, steps, seed)
        row = descriptors(field, earlier)
        file = f"f{i}-k{j}.png"
        image.imsave(destination / file, field, cmap=PALETTE, vmin=0.0, vmax=0.42)
        if (i, j) in hero_cells:
            hero.append({"title": hero_cells[i, j], "label": f"Gray–Scott · F {feed:.3f} · k {kill:.3f}",
                         "image": file, "frames": pack(frames, 0.0, 0.42)})
        rule = DiffusionRule(steps=model.steps)
        local = FieldToricDecoder(d, order, model, rule)
        outcome = ResidualMatching(graph, local, reference).decode(syndromes)
        residual = errors ^ outcome.corrections
        assert not graph.syndrome(residual).any()
        logical = graph.observable_parities(residual).any(axis=1)
        record = {
            "feed": feed, "kill": kill, "image": file, **row,
            "logical_failures": int(logical.sum()), "mwpm_logical_failures": int(baseline.sum()),
            "fallback": int(outcome.fallback.sum()), "shots": int(len(errors)),
            "samples": pack([field], 0.0, 0.42)[0],
        }
        records.append(record)
    fronts = spiral(size)
    image.imsave(destination / "excitable.png", fronts[-1], cmap=PALETTE, vmin=-1.8, vmax=1.85)
    hero.insert(2, {"title": "Curling excitable front", "label": "FitzHugh–Nagumo · activator",
                    "image": "excitable.png", "frames": pack(fronts, -1.8, 1.85)})
    return {"config": cfg, "side": len(fronts[-1][::2, ::2]), "records": records, "hero": hero}


def run_atlas(config: Path, destination: Path) -> None:
    cfg = tomllib.loads(config.read_text(encoding="utf-8"))
    destination.mkdir(parents=True, exist_ok=False)
    atlas = sample(cfg, destination)
    (destination / "atlas.json").write_text(json.dumps(atlas, separators=(",", ":")), encoding="utf-8")
    scalar = [{k: v for k, v in row.items() if k != "samples"} for row in atlas["records"]]
    with (destination / "atlas.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(scalar[0]))
        writer.writeheader()
        writer.writerows(scalar)
    write_banner(destination)
    print(f"Saved {len(scalar)} atlas samples")


def write_banner(directory: Path) -> None:
    preferred = [directory / filename for filename in (
        "f2-k2.png", "f1-k2.png", "excitable.png", "f3-k3.png",
    )]
    ordered = preferred + sorted(directory.glob("f*-k*.png"))
    available = list(dict.fromkeys(path for path in ordered if path.exists()))
    panels = [image.imread(path) for path in available[:4]]
    gap = np.zeros((panels[0].shape[0], 2, panels[0].shape[-1]), dtype=panels[0].dtype)
    gap[..., :3] = (0.26, 0.21, 0.31)
    gap[..., 3] = 1
    framed = [part for panel in panels for part in (gap, panel)]
    banner = np.concatenate(framed[1:], axis=1)
    image.imsave(directory / "banner.png", np.repeat(np.repeat(banner, 2, axis=0), 2, axis=1))
