"""Normalise brightness and contrast of SEM-BSE images with a two-point grey-level stretch.

Two phases present in every image serve as references: the substrate (bottom of the image)
and the coating matrix. Each image is stretched linearly so that

    substrate peak -> --substrate (default 195)      coating matrix peak -> --matrix (default 230)

Use the substrate and matrix grey levels of the image the oxide threshold was calibrated on,
so the threshold keeps its meaning on the normalised images.

Overexposed images (more than 10 % of pixels at 255) have a clipped matrix peak. Their contrast
is estimated from the substrate noise instead; they are flagged in the log and should be retaken.
The SEM data bar at the bottom is copied unchanged.

    python normalize_contrast.py IN_DIR OUT_DIR [--substrate 195] [--matrix 230]

IN_DIR/<sample>/*.tif(f) -> OUT_DIR/<sample>/, plus OUT_DIR/normalization_log.csv.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

SAT_LIMIT = 10.0            # % of pixels at 255 above which the matrix peak counts as clipped


def databar_row(a):
    dark = (a < 20).mean(1)
    for y in range(int(a.shape[0] * 0.8), a.shape[0]):
        if dark[y] > 0.6:
            return y
    return a.shape[0]


def smooth_hist(v):
    return ndi.uniform_filter1d(np.bincount(v.ravel(), minlength=256).astype(float), 5)


def main(src, dst, sub_target, mat_target):
    src, dst = Path(src), Path(dst)
    files = sorted(p for p in src.glob("*/*") if p.suffix.lower() in (".tif", ".tiff"))
    rows = []
    for f in files:
        a = np.asarray(Image.open(f).convert("L"))
        bar = databar_row(a)
        img = a[:bar]
        bottom = img[int(bar * 0.9):]                       # substrate band
        sub = int(np.argmax(smooth_hist(bottom)[60:255])) + 60
        sub_sd = float(bottom[(bottom > sub - 15) & (bottom < sub + 15)].std())
        sat = float((img == 255).mean() * 100)
        h = smooth_hist(img)
        mat = int(np.argmax(h[sub + 10:255])) + sub + 10     # brightest metal peak
        rows.append(dict(f=f, a=a, bar=bar, sub=sub, sub_sd=sub_sd, sat=sat, mat=mat))
    good = [r for r in rows if r["sat"] <= SAT_LIMIT]
    ratio = float(np.median([r["sub_sd"] / (r["mat"] - r["sub"]) for r in good]))
    log = []
    for r in rows:
        clipped = r["sat"] > SAT_LIMIT
        gap = r["sub_sd"] / ratio if clipped else r["mat"] - r["sub"]
        k = (mat_target - sub_target) / gap
        a = r["a"].astype(float)
        out = r["a"].copy()
        out[:r["bar"]] = np.clip(np.round(sub_target + (a[:r["bar"]] - r["sub"]) * k), 0, 255).astype(np.uint8)
        o = dst / r["f"].parent.name / r["f"].name
        o.parent.mkdir(parents=True, exist_ok=True)
        Image.fromarray(out).save(o)
        log.append({"image": f"{r['f'].parent.name}/{r['f'].name}", "substrate_peak": r["sub"],
                    "matrix_peak": "" if clipped else r["mat"], "gap": round(gap, 1),
                    "gain": round(k, 3), "pct_at_255": round(r["sat"], 1),
                    "matrix_peak_clipped": "yes (gap estimated)" if clipped else "no"})
        print(f"{log[-1]['image']:34s} sub {r['sub']:3d} matrix {r['mat']:3d} gap {gap:5.1f} gain {k:5.2f}"
              + ("  CLIPPED (estimated)" if clipped else ""))
    with open(dst / "normalization_log.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(log[0]))
        w.writeheader()
        w.writerows(log)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("in_dir")
    p.add_argument("out_dir")
    p.add_argument("--substrate", type=int, default=195, help="target grey level of the substrate peak")
    p.add_argument("--matrix", type=int, default=230, help="target grey level of the coating matrix peak")
    a = p.parse_args()
    main(a.in_dir, a.out_dir, a.substrate, a.matrix)
