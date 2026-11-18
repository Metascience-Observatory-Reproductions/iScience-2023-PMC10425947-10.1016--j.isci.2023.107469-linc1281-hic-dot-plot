"""Read the dots of Figure 6D out of the article PDF (page 10) and write the transcription CSV.

Needs PyMuPDF (`pip install pymupdf`) and the open-access article PDF saved as
sources/article.pdf (https://pmc-oa-opendata.s3.amazonaws.com/PMC10425947.1/PMC10425947.1.pdf).
It is only needed to regenerate PMC10425947-fig6D-dots.csv and figure_6D_elements.json; replay.py
and checks.py read those two files and need no PDF.

Figure 6D is vector graphics. Each dot is a small circle whose first Bezier point is the centre of
its left edge, so that point's y is the dot's vertical position (PDF points, y downwards). The y axis
has six tick marks (0..5, "Log10(interaction frequency)"); a straight line through them converts the
position to axis units:  value = (y0 - y) / k.
"""
import csv
import json
import sys
from pathlib import Path

import fitz
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "article.pdf"
PAGE = 9                      # page 10 (0-based)

doc = fitz.open(PDF)
page = doc[PAGE]
draws = page.get_drawings()

# -- y axis ticks: short horizontal strokes at x = 76.57..77.75, y between 250 and 360
ticks = []
for d in draws:
    r = d["rect"]
    if d["type"] == "s" and abs(r.x0 - 76.57) < 0.05 and abs(r.x1 - 77.75) < 0.05 and r.height < 0.01:
        ticks.append(d["items"][0][1].y)
ticks = sorted(ticks, reverse=True)           # tick 0 (lowest on the page) first
assert len(ticks) == 6, ticks
slope, y0 = np.polyfit(np.arange(6), ticks, 1)   # y = y0 + slope * value
k = -slope                                        # points per axis unit
print(f"ticks (pt): {[round(t, 4) for t in ticks]}  ->  y0 = {y0:.6f}, k = {k:.6f} pt per unit")

# -- dots: small filled+stroked circles in the plot area, in drawing order
dots = []
for d in draws:
    r = d["rect"]
    if (d["type"] == "fs" and 0.45 < r.width < 0.6 and 0.45 < r.height < 0.6 and d["items"]
            and d["items"][0][0] == "c" and 70 < r.x0 < 175 and 240 < r.y0 < 365):
        p = d["items"][0][1]
        dots.append((d["seqno"], p.x, p.y))
dots.sort()
left = [(x, y) for _, x, y in dots if x < 125]    # x ~ 94-100: "predicted binding sites with corresponding genes"
right = [(x, y) for _, x, y in dots if x >= 125]  # x ~ 148-165: "predicted binding sites with random genes"
# every left dot is drawn twice in a row (two fill+stroke passes); keep one of each pair
assert len(left) == 678 and all(left[i] == left[i + 1] for i in range(0, 678, 2)), len(left)
left = left[0::2]
assert len(left) == len(right) == 339, (len(left), len(right))

with open(HERE / "PMC10425947-fig6D-dots.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["dot", "corresponding_genes_y_pt", "random_genes_y_pt",
                "corresponding_genes_Log10_interaction_frequency", "random_genes_Log10_interaction_frequency"])
    for i, ((_, yl), (_, yr)) in enumerate(zip(left, right), 1):
        w.writerow([i, repr(float(yl)), repr(float(yr)), f"{(y0 - yl) / k:.6f}", f"{(y0 - yr) / k:.6f}"])

# -- the red summary marks: long horizontal strokes (error-bar caps) and the big red marker
bars = []
for d in draws:
    r = d["rect"]
    if d["type"] == "s" and r.height < 0.01 and 13 < r.width < 14 and 140 < r.y0 < 360 and r.x0 > 90:
        bars.append({"x0": round(r.x0, 2), "x1": round(r.x1, 2), "y_pt": float(d["items"][0][1].y)})
bars = sorted({(b["x0"], b["y_pt"]): b for b in bars}.values(), key=lambda b: (b["x0"], b["y_pt"]))
json.dump({"page": PAGE + 1, "tick_y_pt_for_0_to_5": [float(t) for t in ticks],
           "axis_y0_pt": float(y0), "axis_pt_per_unit": float(k), "red_cap_lines": bars},
          open(HERE / "figure_6D_elements.json", "w"), indent=1)
print(f"{len(left)} + {len(right)} dots written; {len(bars)} red cap lines:", bars)
