# Regenerate 43 plotted IHC scores of Figure 1d (T dots 22-64) with base R and compare them with the
# values read from the article PDF by extract_figure_points.py. Exits non-zero on any mismatch.
tol <- 0.005                                   # a.u., see replay.py
f <- list.files(pattern = "-ptges3-ihc-scores\\.csv$")
dots <- read.csv(f[1], stringsAsFactors = FALSE)
tum <- dots[dots$group == "T", ]

set.seed(123)
u <- runif(314)                                # stream positions 0-313
gen <- 10 + 16 * u[272:314]                    # stream positions 271-313 -> T dots 22-64
pub <- tum$ihc_score[22:64]

d <- pub - gen
ok <- sum(abs(d) <= tol)
cat(sprintf("Figure 1d, T dots 22-64: value = 10 + 16 * u, R set.seed(123); largest |published - generated| = %.5f a.u.\n", max(abs(d))))
cat(sprintf("\n%d of %d plotted dots reproduced within %g a.u. in R.\n", ok, length(gen), tol))
quit(status = if (ok == length(gen)) 0 else 1)
