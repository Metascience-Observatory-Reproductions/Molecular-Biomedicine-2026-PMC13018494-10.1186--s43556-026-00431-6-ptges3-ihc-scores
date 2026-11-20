"""Read the plotted dots of Figure 1d (page 4) out of the article PDF and convert them to axis units.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.1186--s43556-026-00431-6.pdf (open access, not redistributed with this repository).
Writes the CSV that every other script of this repository reads:

  one row per plotted dot: group (AN or T), dot number in the order the PDF draws them (the order of the
  rows of the plotted data), PDF x and y coordinates (pt) and the value read off the y axis ("PTGES3
  Expression", IHC score in arbitrary units).

How it works: every dot of the panel is a closed circle of 1.11 pt diameter, filled blue (AN) or red (T)
with a black outline; its centre is the centre of its bounding box. The 87th T dot is not a separate
object: it is the circle at the start of the stroked path that also holds the significance bracket
(the "****"), and is read from that path. The y axis is calibrated from the five tick marks of the
left axis (the horizontal segments of one path); their labels, 0, 10, 20, 30, 40 from the bottom, are
outlined glyphs, not text, and were read off the rendered figure.

Run:  python extract_figure_points.py
"""

import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1186--s43556-026-00431-6.pdf"
OUT = HERE / "Molecular-Biomedicine-2026-PMC13018494-10.1186--s43556-026-00431-6-ptges3-ihc-scores.csv"
PAGE = 4                                   # Figure 1 is on page 4 of the PDF
PANEL = fitz.Rect(440, 355, 530, 435)      # Figure 1d: the plot box and its left axis
TICK_LABELS = [0, 10, 20, 30, 40]          # read off the figure, bottom to top


def circle_centre(items):
    """Centre of the circle formed by four Bezier items, or None."""
    if len(items) < 4 or any(it[0] != "c" for it in items[:4]):
        return None
    pts = [p for it in items[:4] for p in (it[1], it[-1])]
    xs, ys = [p.x for p in pts], [p.y for p in pts]
    w, h = max(xs) - min(xs), max(ys) - min(ys)
    if not (1.0 < w < 1.3 and abs(w - h) < 0.05):
        return None
    return (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2


def axis_ticks(drawings):
    """y coordinates of the horizontal tick segments of the left axis (one stroked path)."""
    for d in drawings:
        r = d.get("rect")
        if r is not None and d.get("type") == "s" and 460 < r.x0 < 465 and r.height > 60 and r.width < 3:
            ys = sorted({round(it[1].y, 4) for it in d["items"] if it[0] == "l" and it[1].y == it[2].y}, reverse=True)
            return ys
    raise SystemExit("left axis ticks not found")


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    drawings = [d for d in page.get_drawings(extended=True) if d.get("type") not in ("clip", "group")]
    ticks = axis_ticks(drawings)                     # bottom (0) to top (40), as PDF y decreasing
    assert len(ticks) == 5, ticks
    b, a = np.polyfit(ticks, TICK_LABELS, 1)         # value = a + b * y
    print(f"axis: value = {a:.5f} + {b:.6f} * y_pt; largest tick residual "
          f"{np.abs(a + b * np.array(ticks) - TICK_LABELS).max():.5f} (tick y {ticks})")
    rows = {"AN": [], "T": []}
    for order, d in enumerate(drawings):
        r = d.get("rect")
        if r is None or not r.intersects(PANEL):
            continue
        c = circle_centre(d["items"])
        if c is None or not (478 < c[0] < 515):
            continue
        if d["type"] == "fs" and d.get("fill"):
            group = "AN" if d["fill"][2] > d["fill"][0] else "T"       # blue or red fill
            rows[group].append((order, c[0], c[1], "filled circle"))
        elif d["type"] == "s" and len(d["items"]) > 4:
            rows["T"].append((order, c[0], c[1], "circle in the bracket path"))
    out = []
    for group in ("AN", "T"):
        for i, (order, x, y, kind) in enumerate(sorted(rows[group]), 1):
            out.append({"group": group, "dot": i, "draw_order": order, "x_pt": f"{x:.4f}", "y_pt": f"{y:.4f}",
                        "ihc_score": f"{a + b * y:.5f}", "pdf_object": kind})
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    n = {g: sum(r["group"] == g for r in out) for g in ("AN", "T")}
    print(f"wrote {OUT.name}: {n['AN']} AN dots and {n['T']} T dots")


if __name__ == "__main__":
    main()
