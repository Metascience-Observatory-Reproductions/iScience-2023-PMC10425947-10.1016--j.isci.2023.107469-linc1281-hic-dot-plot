# Regenerate the 678 dots of Figure 6D of PMC10425947 with base R (the paper reports using R v4.1.0).
# Same recipe as replay.py; writes nothing, exits non-zero on any mismatch.
#
# Figure 6D, "predicted binding sites with corresponding genes" and "... with random genes", y axis
# "Log10(interaction frequency)"; values are dot positions read from the PDF's vector graphics
# (PMC10425947-fig6D-dots.csv), so the pass criterion is the drawing resolution, 0.005 pt.

K <- 20.63637390136717          # points per axis unit
TOL <- 0.005 / K
dots <- read.csv("PMC10425947-fig6D-dots.csv", stringsAsFactors = FALSE)

set.seed(11)
invisible(rnorm(2759))                      # 2,759 draws that are not identified
corresponding <- rnorm(339, mean = 2.5, sd = 0.7)
random_genes  <- abs(rnorm(339, mean = 1.2, sd = 0.5))

ok1 <- sum(abs(dots$corresponding_genes_Log10_interaction_frequency - corresponding) <= TOL)
ok2 <- sum(abs(dots$random_genes_Log10_interaction_frequency - random_genes) <= TOL)
cat(sprintf("corresponding genes: %d of 339 dots reproduced\n", ok1))
cat(sprintf("random genes: %d of 339 dots reproduced\n", ok2))
cat(sprintf("\n%d of 678 dot positions reproduced in R (within 0.005 pt of the drawn position).\n", ok1 + ok2))
quit(status = if (ok1 + ok2 == 678) 0 else 1)
