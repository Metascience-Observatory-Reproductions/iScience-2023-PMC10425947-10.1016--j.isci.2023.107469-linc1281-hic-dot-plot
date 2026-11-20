"""Add the horizontal page position of every dot of Figure 6D (page 10) to a new CSV.

Reads the same dots as extract_dots.py (small filled circles in drawing order) and writes
PMC10425947-fig6D-dot-positions.csv: dot, group, x_pt, y_pt, value (published, axis units).
x_pt is the centre of the dot's drawn circle, y_pt the value already in PMC10425947-fig6D-dots.csv.
Needs PyMuPDF and sources/article.pdf. make_overlays.py reads the CSV this writes.
"""
import csv
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parent
doc = fitz.open(HERE / "sources" / "article.pdf")
draws = doc[9].get_drawings()
dots = []
for d in draws:
    r = d["rect"]
    if (d["type"] == "fs" and 0.45 < r.width < 0.6 and 0.45 < r.height < 0.6 and d["items"]
            and d["items"][0][0] == "c" and 70 < r.x0 < 175 and 240 < r.y0 < 365):
        p = d["items"][0][1]
        dots.append((d["seqno"], (r.x0 + r.x1) / 2, p.y))
dots.sort()
left = [(x, y) for _, x, y in dots if x < 125][0::2]   # each left dot is drawn twice in a row
right = [(x, y) for _, x, y in dots if x >= 125]
ref = list(csv.DictReader(open(HERE / "PMC10425947-fig6D-dots.csv")))
assert len(left) == len(right) == len(ref) == 339
with open(HERE / "PMC10425947-fig6D-dot-positions.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["dot", "group", "x_pt", "y_pt", "published_value"])
    for grp, pts in (("corresponding_genes", left), ("random_genes", right)):
        for i, ((x, y), r) in enumerate(zip(pts, ref), 1):
            assert abs(y - float(r[f"{grp}_y_pt"])) < 1e-3, (grp, i)
            w.writerow([i, grp, repr(float(x)), r[f"{grp}_y_pt"], r[f"{grp}_Log10_interaction_frequency"]])
print("wrote 678 rows")
