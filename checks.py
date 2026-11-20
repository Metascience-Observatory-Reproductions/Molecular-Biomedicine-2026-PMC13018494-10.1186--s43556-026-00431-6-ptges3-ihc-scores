"""Consistency checks for Figure 1d that need no generator knowledge beyond the stream scan of check 5.

Reads the dots written by extract_figure_points.py and, for checks 2 and 5, the article PDF
(sources/10.1186--s43556-026-00431-6.pdf). Needs numpy and scipy; PyMuPDF for check 2.

Run:  python checks.py
"""

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "Molecular-Biomedicine-2026-PMC13018494-10.1186--s43556-026-00431-6-ptges3-ihc-scores.csv"
PDF = HERE / "sources" / "10.1186--s43556-026-00431-6.pdf"
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
AN = np.array([float(r["ihc_score"]) for r in rows if r["group"] == "AN"])
T = np.array([float(r["ihc_score"]) for r in rows if r["group"] == "T"])
RUN = slice(21, 64)                       # T dots 22-64, the reproduced run
other_T = np.r_[T[:21], T[64:]]

print("1. Dot census (Figure 1d, page 4)")
print(f"   AN dots: {len(AN)}; T dots: {len(T)} ({sum(r['pdf_object'] == 'filled circle' for r in rows if r['group'] == 'T')} "
      f"are stand-alone filled circles, {sum(r['pdf_object'] != 'filled circle' for r in rows)} is the circle drawn in the significance-bracket path); "
      f"the caption says n = 87 pairs.")

print("2. Box edges against the dots (box plot: median and IQR, 'Box plots indicate median and IQR')")
if PDF.exists():
    import fitz
    page = fitz.open(str(PDF))[3]
    ticks = None
    for d in page.get_drawings(extended=True):
        r = d.get("rect")
        if r is not None and d.get("type") == "s" and 460 < r.x0 < 465 and r.height > 60 and r.width < 3:
            ticks = sorted({it[1].y for it in d["items"] if it[0] == "l" and it[1].y == it[2].y}, reverse=True)
    b, a = np.polyfit(ticks, [0, 10, 20, 30, 40], 1)
    boxes = {}
    for d in page.get_drawings(extended=True):
        r, fill = d.get("rect"), d.get("fill")
        if r is not None and d.get("type") == "f" and fill and 9.5 < r.width < 10.5 and r.height > 5 and r.x0 > 470:
            col = "AN" if fill[0] < 0.4 < fill[2] else "T" if fill[0] > 0.6 and fill[1] < 0.4 else None
            if col:
                boxes[col] = (a + b * r.y1, a + b * r.y0)         # (Q1, Q3) in axis units
    for name, arr in (("AN", AN), ("T", T), ("T without its 87th dot", T[:86])):
        q1, q3 = np.percentile(arr, [25, 75])
        box = boxes["AN" if name == "AN" else "T"]
        print(f"   {name:24s} dots (n={len(arr)}): Q1 {q1:.3f}, Q3 {q3:.3f};  box edges: Q1 {box[0]:.3f}, Q3 {box[1]:.3f}")
else:
    print("   (PDF not found in sources/, skipped)")

print("3. The reproduced run T dots 22-64")
print(f"   values {T[RUN].min():.3f} to {T[RUN].max():.3f}; mean {T[RUN].mean():.3f}")
inside = int(((other_T >= 10) & (other_T <= 26)).sum())
print(f"   the other {len(other_T)} T dots: range {other_T.min():.2f} to {other_T.max():.2f}, {inside} of {len(other_T)} between 10 and 26, "
      f"median {np.median(other_T):.2f}; whole T group median {np.median(T):.2f}, AN median {np.median(AN):.2f}")
print(f"   heuristic: if a dot were uniform on 10-26, the chance of landing within +-0.005 of a given generated value is "
      f"{0.01 / 16:.1e}; 43 in a row is 10^{43 * np.log10(0.01 / 16):.0f} before allowing for the stream positions searched")

print("4. Paper's statistic: paired t-test, P < 0.0001 (Fig. 1 caption, 'Statistical analysis'); row-order pairing is an assumption")
n = min(len(AN), len(T))
tt = stats.ttest_rel(T[:n], AN[:n])
wx = stats.wilcoxon(T[:n], AN[:n])
print(f"   dots paired in drawing order (n = {n}): mean T - AN = {np.mean(T[:n] - AN[:n]):.2f}, t = {tt.statistic:.2f}, p = {tt.pvalue:.1e}; "
      f"Wilcoxon p = {wx.pvalue:.1e}; the pairing lines of the figure are merged into a few paths and were not read")
mw = stats.mannwhitneyu(T, AN)
print(f"   unpaired, all 87 + 87 dots: Mann-Whitney p = {mw.pvalue:.1e}")

print("5. Scan of every other dot against the first stream of R seed 123 (windows of 5 consecutive dots, free a + b*draw, max residual 0.002 a.u.)")
from replay import r_set_seed, unif_rand  # same R port as replay.py


def scan(name, arr, stream, k=5, tol=0.002):
    W = np.lib.stride_tricks.sliding_window_view(stream, k)
    um = W.mean(1, keepdims=True)
    den = ((W - um) ** 2).sum(1)
    hits = []
    for i in range(len(arr) - k + 1):
        y = arr[i:i + k]
        bb = ((W - um) * (y - y.mean())).sum(1) / den
        aa = y.mean() - bb * um[:, 0]
        res = np.abs(aa[:, None] + bb[:, None] * W - y).max(1)
        hits += [(i + 1, int(s)) for s in np.where(res < tol)[0]]
    return hits


u = unif_rand(r_set_seed(123), 20000)
rs = r_set_seed(123)
u12 = unif_rand(rs, 12000).reshape(-1, 2)                      # R's default normal: two uniforms per normal
z = stats.norm.ppf((np.floor(134217728.0 * u12[:, 0]) + u12[:, 1]) / 134217728.0)
for label, stream in (("20000 uniform draws", u), ("6000 normal draws", z)):
    for name, arr in (("AN", AN), ("T", T)):
        h = scan(name, arr, stream)
        in_run = [x for x in h if name == "T" and 18 <= x[0] <= 60 and x[1] == 271 + x[0] - 22]
        print(f"   {name:2s} vs {label}: {len(h)} windows within 0.002 a.u.; {len(in_run)} of them are the reproduced run (T dots 22-64); "
              f"{len(h) - len(in_run)} anywhere else")
