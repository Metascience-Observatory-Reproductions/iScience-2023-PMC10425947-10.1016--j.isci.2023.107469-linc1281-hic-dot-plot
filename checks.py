"""Consistency checks on Figure 6D of PMC10425947 that need no random-number generator.

Reads PMC10425947-fig6D-dots.csv, figure_6D_elements.json and (after `python replay.py`) compare.csv.
Run:  python checks.py
"""
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "PMC10425947-fig6D-dots.csv", encoding="utf-8")))
el = json.load(open(HERE / "figure_6D_elements.json"))
yl = np.array([float(r["corresponding_genes_y_pt"]) for r in rows])
yr = np.array([float(r["random_genes_y_pt"]) for r in rows])
vl = np.array([float(r["corresponding_genes_Log10_interaction_frequency"]) for r in rows])
vr = np.array([float(r["random_genes_Log10_interaction_frequency"]) for r in rows])
y0, k = el["axis_y0_pt"], el["axis_pt_per_unit"]


def skew_kurt(v):
    z = (v - v.mean()) / v.std()
    return (z ** 3).mean(), (z ** 4).mean() - 3


print("1. Axis calibration (page 10, y axis ticks 0..5)")
t = np.array(el["tick_y_pt_for_0_to_5"])
res = t - (y0 - k * np.arange(6))
print(f"   six ticks fit y = {y0:.4f} - {k:.4f} * value; largest tick residual {np.abs(res).max():.4f} pt")

print("2. The two groups (339 dots each, axis units)")
for name, v in (("corresponding genes", vl), ("random genes", vr)):
    s, kt = skew_kurt(v)
    print(f"   {name}: n={len(v)} mean={v.mean():.4f} SD={v.std(ddof=1):.4f} min={v.min():.4f} "
          f"max={v.max():.4f} skewness={s:.3f} excess kurtosis={kt:.3f}")

print("3. Red mean +/- SD marks in the figure equal the mean +/- SD of the dots")
caps = el["red_cap_lines"]
for name, v, xmax in (("corresponding genes", vl, 125), ("random genes", vr, 1e9)):
    cs = sorted((y0 - c["y_pt"]) / k for c in caps if (c["x0"] < 125) == (xmax == 125))
    m, sd = v.mean(), v.std(ddof=1)
    print(f"   {name}: cap lines at {cs[0]:.4f} and {cs[1]:.4f}; dots mean-SD {m - sd:.4f}, mean+SD {m + sd:.4f}")

print("4. Dot order: the dots are drawn in an unsorted order (not by value)")
for name, v in (("corresponding genes", vl), ("random genes", vr)):
    up = (np.diff(v) > 0).mean()
    print(f"   {name}: {100 * up:.1f}% of consecutive dots rise")

print("5. Agreement with the generated positions (needs compare.csv from replay.py)")
cmp_path = HERE / "compare.csv"
if cmp_path.exists():
    c = list(csv.DictReader(open(cmp_path, encoding="utf-8")))
    for col in ("corresponding_genes", "random_genes"):
        d = np.array([float(r[f"{col}_diff"]) for r in c])
        print(f"   {col}: largest |published - generated| = {np.abs(d).max():.2e} axis units "
              f"= {np.abs(d).max() * k:.4f} pt; rms {np.sqrt((d ** 2).mean()) * k:.4f} pt "
              f"(content stream stores coordinates to 0.001 pt)")
    # the dots whose underlying draw is negative
    gen = np.array([float(r["random_genes_generated"]) for r in c])
    pub = np.array([float(r["random_genes_published"]) for r in c])
    small = np.where(pub < 0.05)[0]
    print(f"   random genes dots below 0.05: {[(int(i) + 1, float(pub[i]), round(float(gen[i]), 6)) for i in small]} "
          "(dot number, drawn value, generated value)")
else:
    print("   run python replay.py first")
