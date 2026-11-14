# Regenerate Supplementary Data sheet "Sup11a" (Nature Communications 2025, DOI 10.1038/s41467-025-63957-3)
# with R's default generator (set.seed(123), Mersenne-Twister, Inversion, Rejection). Base R only.
# Compares every cell with the transcribed sheet and exits non-zero unless all of them reproduce.
# Run:  Rscript replay.R

pub <- read.csv(setdiff(Sys.glob("*.csv"), "compare.csv")[1], colClasses = "character")

set.seed(123)
x   <- rnorm(1000, 1000, 300)
y   <- 1.5 * x + rnorm(1000, 0, 200)
idx <- sample(1:1000, 20)
y[idx] <- y[idx] + rnorm(20, 0, 1500)
fit  <- lm(y ~ x)
pred <- fitted(fit); res <- residuals(fit); s <- sd(res)
gen <- list(x = x, y = y, std_resid = res / s, predicted = pred,
            parallel_upper = pred + 0.5 * s, parallel_lower = pred - 0.5 * s,
            Outlier_lower = pred - 2 * s, Outlier_upper = pred + 2 * s)
sr <- res / s
colors <- ifelse(sr > 2, "#D0587E", ifelse(sr < -2, "#4C62AB", ifelse(abs(sr) < 0.5, "#B4EEB4", "grey")))

total <- 0; n <- 0
for (nm in names(gen)) {
  p <- as.numeric(pub[[nm]]); g <- gen[[nm]]; d <- p - g
  if (nm %in% c("x", "y")) {   # half a unit of the 15th significant digit, plus 4 ulp of float noise
    tol <- 0.5 * 10^(floor(log10(abs(p))) - 14) + 4 * 2.2e-16 * abs(p); kind <- "exact at 15 digits"
  } else {                     # fitted columns: 1e-12 relative
    tol <- 1e-12 * pmax(abs(p), 1); kind <- "within 1e-12 relative"
  }
  k <- sum(abs(d) <= tol)
  cat(sprintf("%s: %d of %d reproduced (%s)\n", nm, k, length(p), kind))
  total <- total + k; n <- n + length(p)
}
k <- sum(colors == pub$colors)
cat(sprintf("colors: %d of %d reproduced (text)\n", k, length(colors)))
total <- total + k; n <- n + length(colors)
cat(sprintf("\n%d of %d published cells reproduced from the seed-123 R stream\n", total, n))
quit(status = if (total == n) 0 else 1)
