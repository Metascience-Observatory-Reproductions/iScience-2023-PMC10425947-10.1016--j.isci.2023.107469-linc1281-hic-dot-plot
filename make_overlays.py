"""Overlay the generated values on Figure 6D of the article PDF (page 10).

Left: the figure as published. Right: the same figure with
  - every dot that replay.py reproduces circled in red,
  - the generated value (R set.seed(11); rnorm) drawn as a black cross at the dot's own x position
    and the y position of the generated value,
  - dots that are not reproduced circled in grey (there are none),
  - each group labelled with its stream positions and constants.

Writes overlays/figure_6_overlay.png and close-ups overlays/figure_6_zoom_<group>.png.
Needs PyMuPDF, NumPy and matplotlib, sources/article.pdf, compare.csv (written by replay.py) and
PMC10425947-fig6D-dot-positions.csv (written by extract_dot_x.py).
"""
import csv
import json
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "article.pdf"
OUT = HERE / "overlays"
PAGE = 9                       # page 10 (0-based)
ZOOM = 6                       # render scale (pixels per pt)
RED = "#d62728"
HALO = [pe.withStroke(linewidth=1.3, foreground="white")]   # white edge so markers show on black dots and red bars

AX = json.load(open(HERE / "figure_6D_elements.json"))
Y0, K = AX["axis_y0_pt"], AX["axis_pt_per_unit"]    # y_pt = Y0 - K * value (the repository's calibration)
TOL = 0.005 / K                                      # replay.py's pass limit: 0.005 pt in axis units

GROUPS = {   # group -> (label on the figure, recipe label)
    "corresponding_genes": ("predicted binding sites with corresponding genes",
                            "draws 2759-3097\n2.5 + 0.7 z"),
    "random_genes": ("predicted binding sites with random genes",
                     "draws 3098-3436\n|1.2 + 0.5 z|"),
}
GENERATOR = "R set.seed(11); rnorm()"


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def load():
    cmp_ = {(r["dot"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    rows = []
    for r in csv.DictReader(open(HERE / "PMC10425947-fig6D-dot-positions.csv")):
        c = cmp_[r["dot"]]
        pub, gen = float(c[f"{r['group']}_published"]), float(c[f"{r['group']}_generated"])
        assert abs(pub - float(r["published_value"])) < 1e-9
        rows.append({"group": r["group"], "dot": int(r["dot"]), "x": float(r["x_pt"]), "y": float(r["y_pt"]),
                     "value": pub, "generated": gen, "diff": pub - gen,
                     "y_gen": Y0 - K * gen, "ok": abs(pub - gen) <= TOL})
    return rows


def main():
    OUT.mkdir(exist_ok=True)
    d = load()
    sim = [r for r in d if r["ok"]]
    other = [r for r in d if not r["ok"]]
    page = fitz.open(PDF)[PAGE]

    # crop: panel D with axes, tick labels and group labels
    clip = fitz.Rect(56, 246, 187.5, 378)
    img = render(page, clip)
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]
    xy = lambda rows, k="y": ([r["x"] for r in rows], [r[k] for r in rows])

    w_in = 5.0
    h_in = w_in * clip.height / clip.width
    pt_per_page_pt = w_in * 72 / clip.width            # matplotlib points per PDF point
    ring_s = (1.2 * pt_per_page_pt) ** 2               # ring diameter 1.2 pt of the page
    cross_s = (0.9 * pt_per_page_pt) ** 2

    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in + 0.2, h_in + 1.0), dpi=200)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")
    axes[0].set_title("Figure 6D as published", fontsize=10)
    axes[1].set_title(f"Figure 6D: {len(sim)} of {len(d)} dots reproduced by {GENERATOR}", fontsize=10)

    ax = axes[1]
    if other:
        ax.scatter(*xy(other), s=ring_s, facecolors="none", edgecolors="0.55", linewidths=0.4)
    ax.scatter(*xy(sim), s=ring_s, facecolors="none", edgecolors=RED, linewidths=0.45, path_effects=HALO)
    ax.scatter(*xy(sim, "y_gen"), s=cross_s, marker="+", color="black", linewidths=0.35, path_effects=HALO)
    for g, (_, label) in GROUPS.items():
        col = [r for r in sim if r["group"] == g]
        if col:
            ax.annotate(label, (np.mean([r["x"] for r in col]), min(r["y"] for r in col) - 5),
                        ha="center", va="bottom", fontsize=6, color=RED,
                        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=RED, lw=0.5, alpha=0.95))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published dot, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="published dot, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.text(0.5, 0.075, f"max |published - generated| in this figure: {max(abs(r['diff']) for r in sim):.5f} "
             "(axis units, Log10(interaction frequency))", ha="center", fontsize=7.5, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.14, wspace=0.03)
    fig.savefig(OUT / "figure_6_overlay.png")
    plt.close(fig)

    # close-ups: a window around the middle of each group, to show that the crosses sit on the dots
    for g, (name, label) in GROUPS.items():
        col = [r for r in d if r["group"] == g]
        cx, cy = xy(col)
        ymid = float(np.median(cy))
        zc = fitz.Rect(min(cx) - 3, ymid - 14, max(cx) + 3, ymid + 14)
        pix = page.get_pixmap(matrix=fitz.Matrix(20, 20), clip=zc)
        zimg = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]
        zw = 5.0
        fz, axz = plt.subplots(figsize=(zw, zw * zc.height / zc.width + 0.8), dpi=170)
        axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
        s_ring = (0.85 * zw * 72 / zc.width) ** 2
        okc = [r for r in col if r["ok"] and zc.y0 <= r["y"] <= zc.y1]
        axz.scatter(*xy(okc), s=s_ring, facecolors="none", edgecolors=RED, linewidths=0.6, path_effects=HALO)
        axz.scatter(*xy(okc, "y_gen"), s=s_ring * 0.6, marker="+", color="black", linewidths=0.5, path_effects=HALO)
        axz.set_xlim(zc.x0, zc.x1)
        axz.set_ylim(zc.y1, zc.y0)
        axz.axis("off")
        fz.suptitle(f"Figure 6D, {name}: close-up of the middle of the group\n"
                    f"red ring = published dot, black + = generated value ({label.replace(chr(10), ', ')})",
                    fontsize=6.5)
        fz.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.01)
        fz.savefig(OUT / f"figure_6_zoom_{g}.png")
        plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")), f"{len(sim)} of {len(d)}")


if __name__ == "__main__":
    main()
