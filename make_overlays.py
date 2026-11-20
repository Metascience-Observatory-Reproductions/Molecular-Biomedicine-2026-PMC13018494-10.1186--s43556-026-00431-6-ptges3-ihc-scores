"""Overlay the generated values on Figure 1d of the article PDF.

Left: the panel as published. Right: the same panel with
  - a red ring around every dot that replay.py reproduces (T dots 22-64),
  - a black + at the generated value (10 + 16 u of R set.seed(123); runif()), drawn at the dot's own x position
    and the y position of the generated value,
  - a grey ring around every other extracted dot (not reproduced),
  - a label with the stream positions and the constants.
Writes overlays/figure_1_overlay.png and overlays/figure_1_zoom_T_dots_22-64.png.
Needs PyMuPDF, NumPy and matplotlib. Run extract_figure_points.py and replay.py first (they write the CSV files).
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1186--s43556-026-00431-6.pdf"
DOTS = HERE / "Molecular-Biomedicine-2026-PMC13018494-10.1186--s43556-026-00431-6-ptges3-ihc-scores.csv"
OUT = HERE / "overlays"
ZOOM = 6                                   # render scale, pixels per pt
RED = "#d62728"


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    gen = {int(r["T_dot"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    d = []
    for r in csv.DictReader(open(DOTS)):
        g = gen.get(int(r["dot"])) if r["group"] == "T" else None
        d.append({"group": r["group"], "x": float(r["x_pt"]), "y": float(r["y_pt"]), "value": float(r["ihc_score"]),
                  "generated": float(g["generated"]) if g else None, "diff": float(g["diff"]) if g else None})
    # y position (pt) of a value: value is linear in y_pt (the axis calibration of the extraction)
    slope, icpt = np.polyfit([r["value"] for r in d], [r["y"] for r in d], 1)
    for r in d:
        r["y_gen"] = slope * r["generated"] + icpt if r["generated"] is not None else None
    sim = [r for r in d if r["generated"] is not None]
    other = [r for r in d if r["generated"] is None]
    xy = lambda rows, k="y": ([r["x"] for r in rows], [r[k] for r in rows])

    page = fitz.open(str(PDF))[3]
    clip = fitz.Rect(436, 350, 534, 458)
    img = render(page, clip)
    fig, axes = plt.subplots(1, 2, figsize=(11, 6.2), dpi=200)
    for ax in axes:
        ax.imshow(img, extent=[clip.x0, clip.x1, clip.y1, clip.y0], interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")
    axes[0].set_title("Figure 1d as published", fontsize=11)
    axes[1].set_title(f"Figure 1: {len(sim)} of {len(d)} dots reproduced by R set.seed(123); runif()", fontsize=10.5)
    ax = axes[1]
    ax.scatter(*xy(other), s=90, facecolors="none", edgecolors="0.6", linewidths=0.6)
    ax.scatter(*xy(sim), s=95, facecolors="none", edgecolors=RED, linewidths=0.9)
    ax.scatter(*xy(sim, "y_gen"), s=40, marker="+", color="white", linewidths=2.2)   # white halo under the cross
    ax.scatter(*xy(sim, "y_gen"), s=40, marker="+", color="black", linewidths=0.8)
    ax.annotate("T dots 22-64\ndraws 271-313\n10 + 16 u", (524, 400), ha="left", va="center", fontsize=6.5, color=RED,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=RED, lw=0.5, alpha=0.95))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published dot, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value (10 + 16 u)"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="extracted dot, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.5, frameon=False)
    fig.text(0.5, 0.065, f"largest |published - generated| in this figure: {max(abs(r['diff']) for r in sim):.5f} a.u.",
             ha="center", fontsize=8, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.94, bottom=0.12, wspace=0.03)
    fig.savefig(OUT / "figure_1_overlay.png")
    plt.close(fig)

    # close-up of the reproduced run, to show that the crosses sit on the dots
    cx, cy = xy(sim)
    zc = fitz.Rect(min(cx) - 6, min(cy) - 5, max(cx) + 6, max(cy) + 5)
    zimg = render(page, zc)
    fz, axz = plt.subplots(figsize=(3.4, 3.4 * zc.height / zc.width + 0.7), dpi=250)
    axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    axz.scatter(cx, cy, s=1300, facecolors="none", edgecolors=RED, linewidths=0.9)
    axz.scatter(*xy(sim, "y_gen"), s=220, marker="+", color="white", linewidths=2.4)   # white halo under the cross
    axz.scatter(*xy(sim, "y_gen"), s=220, marker="+", color="black", linewidths=1.0)
    axz.set_xlim(zc.x0, zc.x1)
    axz.set_ylim(zc.y1, zc.y0)
    axz.axis("off")
    axz.set_title("Figure 1d, T dots 22-64 (close-up)\nred ring = published dot, black + = 10 + 16 u", fontsize=7)
    fz.tight_layout()
    fz.savefig(OUT / "figure_1_zoom_T_dots_22-64.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
