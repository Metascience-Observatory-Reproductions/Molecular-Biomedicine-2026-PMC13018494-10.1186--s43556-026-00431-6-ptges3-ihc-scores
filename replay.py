"""Regenerate 43 plotted IHC scores of Figure 1d from R's set.seed(123); runif().

Paper: "Nuclear prostaglandin E synthase 3 promotes hepatocellular carcinoma growth with
immunosuppressive macrophage polarization via the SP1/TGF-beta axis", Molecular Biomedicine 7, 2026,
article 37. https://doi.org/10.1186/s43556-026-00431-6

The values are the heights of the tumour (T) dots of the paired dot/box plot "PTGES3 Expression,
Institutional IHC (n = 87)" in Figure 1d, read from the vector graphics of the article PDF by
extract_figure_points.py and written to the CSV next to this script. This script regenerates them
with NumPy only:

    set.seed(123)
    u <- runif(314)                    # uniform draws in stream order
    T dots 22-64  =  10 + 16 * u[272:314]       # the 271 draws before are not shown in the figure

and compares every one of those 43 dots with the generated value. A dot position in a PDF has no printed
digits: its y coordinate is stored to 0.001 pt and the axis ticks themselves deviate from a straight line
by up to 0.001 a.u. The comparison therefore uses a tolerance of TOL = 0.005 a.u. (0.008 pt, under 1% of
the 1.11 pt dot diameter) instead of a printed rounding step.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, 32-bit word times 2^-32); `Rscript replay.R` gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Molecular-Biomedicine-2026-PMC13018494-10.1186--s43556-026-00431-6-ptges3-ihc-scores.csv"
TOL = 0.005                  # a.u.; see the docstring
SEED = 123
SKIP = 271                   # draws of the stream before the first matched dot
FIRST_DOT, N = 22, 43        # T dots 22-64 are drawn from stream positions 271-313 (0-based)
A, B = 10.0, 16.0            # value = 10 + 16 * u, i.e. uniform on 10-26


def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def main():
    u = unif_rand(r_set_seed(SEED), SKIP + N)[SKIP:]
    gen = A + B * u
    dots = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if r["group"] == "T"]
    out, ok = [], 0
    for k in range(N):
        d = dots[FIRST_DOT - 1 + k]
        pub = float(d["ihc_score"])
        g = float(gen[k])
        diff = pub - g
        ok += abs(diff) <= TOL
        out.append({"T_dot": d["dot"], "draw_order": d["draw_order"], "stream_position": SKIP + k,
                    "published": d["ihc_score"], "generated": repr(g),
                    "diff": "0" if diff == 0 else f"{diff:.2e}"})
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    worst = max(abs(float(r["diff"])) for r in out)
    print(f"Figure 1d, T dots {FIRST_DOT}-{FIRST_DOT + N - 1}: value = {A:g} + {B:g} * u, "
          f"R set.seed({SEED}), stream positions {SKIP}-{SKIP + N - 1}; largest |published - generated| = {worst:.5f} a.u.")
    print(f"\n{ok} of {N} plotted dots reproduced within {TOL} a.u.")
    sys.exit(0 if ok == N else 1)


if __name__ == "__main__":
    main()
