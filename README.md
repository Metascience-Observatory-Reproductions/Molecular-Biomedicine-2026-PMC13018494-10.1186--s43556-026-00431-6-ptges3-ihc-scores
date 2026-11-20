# Reproducing data in "Nuclear prostaglandin E synthase 3 promotes hepatocellular carcinoma growth with immunosuppressive macrophage polarization via the SP1/TGF-β axis" with a random number generator

**Summary**

- The heights of 43 dots of the paired dot/box plot "PTGES3 Expression, Institutional IHC (n = 87)" (Figure 1d, tumour "T" group, dots 22–64 in drawing order) equal `10 + 16 * u` for the uniform draws `u` of R's `set.seed(123); runif()`, stream positions 271–313. `python replay.py` reproduces all 43 (largest difference 0.00093 a.u.).
- The caption calls the dots "paired quantification of IHC scores (arbitrary units, a.u.)" of a tissue microarray of 87 patient pairs. The article never says that any value was generated or simulated.
- The other 131 dots of the panel (all 87 AN dots, 44 T dots) are **not** reproduced by any window of the first 20,000 uniform or 6,000 normal draws of this seed. The box edges of the T box equal the quartiles of all 87 T dots, the 43 reproduced ones included.
- These are dot positions in a vector figure, not printed digits, so the match is to the figure's resolution (0.005 a.u. tolerance, about 0.008 pt), not to a printed rounding step.

## Paper

Wang N, Chen W, Shen S, Qi J, Wang S, Wang R, Li M, Chen Z, Chen J, Hong B, Wang H. "Nuclear prostaglandin E synthase 3 promotes hepatocellular carcinoma growth with immunosuppressive macrophage polarization via the SP1/TGF-β axis". *Molecular Biomedicine* 2026; 7: article 37.
DOI: [10.1186/s43556-026-00431-6](https://doi.org/10.1186/s43556-026-00431-6) · Europe PMC: [PMC13018494](https://europepmc.org/article/PMC/PMC13018494)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Figure 1d is a paired dot/box plot with one blue dot per adjacent non-tumour (AN) sample and one red dot per tumour (T) sample, y axis "PTGES3 Expression" (0–40), x axis "Institutional IHC (n = 87)", with grey lines joining matched samples.

- Figure 1 caption, panel d: "Immunohistochemical (IHC) validation in tissue microarrays. Representative staining of PTGES3 in paired normal and tumor tissues (n = 87 pairs)." Further on: "Right, paired quantification of IHC scores (arbitrary units, a.u.). Box plots indicate median and IQR; gray lines connect matched samples."
- Methods, "Clinical specimens and public datasets": "a tissue microarray initially containing 90 pairs of primary HCC and matched adjacent non-tumor tissues was obtained from Shanghai Kewan Biology Co., Ltd." and "Three pairs were excluded due to tissue detachment during immunostaining, resulting in a final cohort of 87 pairs."
- Results: "Quantitative scoring confirmed that PTGES3 protein levels were significantly higher in tumor regions than in paired normal tissues (P < 0.0001; Fig. 1d)." The Methods describe no scoring procedure for the IHC scores.
- Statistical analysis (Figure 1 caption): "Data are presented as mean ± SEM (c) or median with interquartile range (a, d)" and "paired t-test (d)". "Statistical analyses were performed using GraphPad Prism 10.3.0 and R 4.4.1."
- Data availability: sequencing data in GSA (PRJCA044755) and public GEO/ICGC cohorts; no statement about the IHC scores, and no spreadsheet of them was screened. Table S2 (baseline characteristics) was not available to this review.
- No sentence of the article mentions simulated, synthetic, illustrative or random values; the only randomisation mentioned is the allocation of mice to AAV groups.

The figure is a vector graphic. `extract_figure_points.py` reads the 87 + 87 dots from page 4 of the article PDF and converts their PDF y coordinates to axis units with the five tick marks of the left axis (largest tick residual 0.0009 a.u.). The 87th T dot is not a separate PDF object: it is the circle at the start of the path that also draws the "****" bracket.

## Finding

```r
set.seed(123)
u <- runif(314)                      # uniform draws, stream positions 0-313
t_dots_22_to_64 <- 10 + 16 * u[272:314]   # the first 271 draws are not shown in this panel
print(t_dots_22_to_64)
```

- The 43 values are consecutive draws (R indices 272–314, stream positions 271–313) mapped linearly onto 10–26, one per T dot in the order the PDF draws the dots (the order of the rows of the plotted data). The constants `10` and `16` are round; the lower bound 10 coincides with the figure's "10" tick (within 0.001 a.u.).
- The values are **unrounded**: the dots are placed at the generated value to within 0.001 a.u.
- The 271 draws before position 271 are not visible in this panel; no AN dot and no other T dot matches them (see "Not explained").
- The paper does not say that these values were simulated.
- `python replay.py` prints `43 of 43 plotted dots reproduced within 0.005 a.u.`; `Rscript replay.R` prints `43 of 43 plotted dots reproduced within 0.005 a.u. in R.`

## Published vs generated values

Values are IHC scores in a.u. read from the figure; all 43 rows are in `compare.csv`.

<table>
<tr><th rowspan="2">T dot (drawing order)</th><th rowspan="2">stream position</th><th colspan="3">PTGES3 Expression, T group (a.u.)</th></tr>
<tr><th>published (read from the PDF)</th><th>generated, 10 + 16 u</th><th>published &minus; generated</th></tr>
<tr><td>22</td><td>271</td><td>10.102</td><td>10.101</td><td>+0.0008</td></tr>
<tr><td>23</td><td>272</td><td>11.153</td><td>11.153</td><td>+0.0002</td></tr>
<tr><td>24</td><td>273</td><td>12.628</td><td>12.627</td><td>+0.0003</td></tr>
<tr><td>25</td><td>274</td><td>22.326</td><td>22.325</td><td>+0.0005</td></tr>
<tr><td>26</td><td>275</td><td>21.764</td><td>21.763</td><td>+0.0006</td></tr>
<tr><td colspan="5">&hellip; (T dots 27&ndash;59: see <code>compare.csv</code>)</td></tr>
<tr><td>60</td><td>309</td><td>17.876</td><td>17.877</td><td>-0.0003</td></tr>
<tr><td>61</td><td>310</td><td>16.232</td><td>16.233</td><td>-0.0009</td></tr>
<tr><td>62</td><td>311</td><td>17.434</td><td>17.435</td><td>-0.0005</td></tr>
<tr><td>63</td><td>312</td><td>21.413</td><td>21.412</td><td>+0.0006</td></tr>
<tr><td>64</td><td>313</td><td>10.885</td><td>10.885</td><td>+0.0001</td></tr>
</table>

## Figure overlays

Red ring: published dot that `replay.py` reproduces; black `+`: the generated value; grey ring: extracted dot that is not reproduced.

![Figure 1: 43 of 174 dots reproduced](overlays/figure_1_overlay.png)

Figure 1 of Wang et al. 2026 (CC BY 4.0), with markers added.

![Figure 1d, T dots 22-64, close-up](overlays/figure_1_zoom_T_dots_22-64.png)

Close-up of the reproduced dots; Figure 1 of Wang et al. 2026 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Dot census.** 87 AN dots and 87 T dots are drawn (86 stand-alone circles, plus the circle inside the bracket path), matching "n = 87 pairs".
2. **Box edges.** The AN box edges (3.910, 13.265) equal the quartiles of the 87 AN dots (3.911, 13.266). The T box edges (10.907, 23.252) equal the quartiles of all 87 T dots (10.906, 23.253) but not of the 86 stand-alone ones (10.955, 23.347): the boxes were drawn from data that include the reproduced values.
3. **The reproduced run.** T dots 22–64 span 10.102 to 25.714 (mean 16.678). The other 44 T dots span 1.67 to 35.40 (median 14.02), 11 of them between 10 and 26. If a dot were uniform on 10–26, the chance that it lies within ±0.005 of a given generated value is 6.3e-04; 43 in a row is of the order of 10^-138, before allowing for the stream positions searched (a heuristic, not a formal test).
4. **The paper's statistic.** Pairing dots in drawing order (an assumption: the pairing lines are merged into a few paths and were not read), the paired t-test gives t = 7.93, p = 7.2e-12 and Wilcoxon p = 5.2e-11; unpaired Mann–Whitney p = 5.2e-08. The caption's "P < 0.0001" and "****" are consistent with these dots.
5. **Scan of the rest.** Windows of 5 consecutive dots were fitted freely (`a + b * draw`, residual ≤ 0.002 a.u.) against the first 20,000 uniform and 6,000 normal draws of `set.seed(123)`: the T group gives 39 windows, all inside the reproduced run; the AN group and the rest of the T group give none.

## Not explained

- **All 87 AN dots and T dots 1–21 and 65–87** are not reproduced by the stream scan of item 5 (a different seed, generator or transformation is not excluded: the screen tested 24 generator specifications and 1,104 seeds on this PDF and reported only this block).
- **The 271 draws before stream position 271.** What consumed them is unknown.
- **Why the dots sit at 10 + 16 u.** The same numbers would arise if 43 consecutive T rows all had one score (18) and a vertical jitter of ±8 a.u. had been added by plotting software. This cannot be settled from the figure alone; the scores behind it would settle it.
- **Pairing.** The grey matching lines were not read, so which AN dot pairs with which T dot is unknown, and the paired statistics in item 4 assume drawing order.
- **Whether the dots are the authors' IHC scores.** The article gives no scoring procedure, and the underlying values are not published in the files this review had.

## Technical notes

- R's `set.seed(123)` scrambles the seed with 50 + 625 steps of the linear congruential generator `69069 s + 1`, then loads the 624-word Mersenne Twister state; `runif()` is the 32-bit output times 2^-32 (`replay.py` ports this; `replay.R` calls R itself).
- Stream positions are 0-based: position 271 is the 272nd draw, `runif(314)[272]` in R.
- A dot's y coordinate is stored to about 0.001 pt (0.0006 a.u.) and the tick marks deviate from a line by up to 0.0009 a.u., hence the 0.005 a.u. tolerance. The differences of the 43 dots range from −0.00093 to 0.00076 a.u.
- Tick labels (0, 10, 20, 30, 40) are outlined glyphs, not text, and were read off the rendered figure.
- The "Generator details" table below is written automatically from the screen's fit. It shows `0 of 41` because it applies the tolerance of a float32 printed value (about 4e-8 pt) to PDF coordinates, and it works in PDF points (`410.537 - 26.063 u`, the same map as `10 + 16 u` after the axis conversion); it also set aside two of the 43 values as lying at a bound. At the figure's own resolution (0.005 a.u.) all 43 match, as `replay.py` and `replay.R` show.

## Open checks

- The authors' IHC scores (Table S2 or the raw scoring sheet) would show whether rows 22–64 of the T group hold these values.
- Whether the figure was drawn with a jitter option (and which) cannot be seen in the PDF.
- No earlier version (preprint, thesis) was searched for or compared.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13018494.1/PMC13018494.1.pdf [page 4], y 'p4-fam103' | — (R's generator) | R: `set.seed(123)`, then `410.53720923802774 + -26.063252229223373 * runif(314)` | 271–313 | 0 of 41 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Molecular-Biomedicine-2026-PMC13018494-10.1186--s43556-026-00431-6-ptges3-ihc-scores.csv` | the 87 + 87 plotted dots of Figure 1d with PDF coordinates and axis values |
| `extract_figure_points.py` | reads the dots and axis ticks from `sources/<doi>.pdf` and writes the CSV |
| `replay.py`, `replay.R` | regenerate the 43 values (NumPy only; base R), write or check `compare.csv` |
| `compare.csv` | published, generated and difference for each reproduced dot |
| `checks.py` | the supporting observations and the stream scan |
| `make_overlays.py`, `overlays/` | overlay figures |
| `requirements.txt`, `.gitignore` | dependencies; `sources/` (the article PDF) is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python extract_figure_points.py   # needs sources/10.1186--s43556-026-00431-6.pdf (open access)
python replay.py
Rscript replay.R
python checks.py
python make_overlays.py
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This work was supported by the National Natural Science Foundation of China (Grant No. 81872438), the Program of Research and Development of Key Common Technologies and Engineering of Major Scientific and Technological Achievements in Hefei (Grant No. 2021YL007), and the Collaborative Innovation Program of Hefei Science Center, Chinese Academy of Sciences (Grant No. 2022HSC-CIP015)."
