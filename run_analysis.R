# Reproduces every number and figure in the README.   Usage: Rscript run_analysis.R
source("R/functions.R")
dir.create("figures", showWarnings = FALSE)
p <- params
fmt <- function(s) sprintf("%.2f [%.2f, %.2f]", s["value"], s["lo"], s["hi"])
cat(sprintf("alpha = mu + sigma^2/2 = %.4f  (< 0, so early exercise can pay off)\n", alpha_of(p)))

# 1. Original homework result: textbook policy, 100,000 runs, seed 42 ----------
set.seed(42)
n_sim <- 100000
gains <- replicate(n_sim, simulate_once(p))
book_hw <- summarise(gains)
cat("\n1) Textbook policy (original homework)\n")
cat(sprintf("   Value: %s | P(payoff > 0) = %.1f%%\n", fmt(book_hw), 100 * mean(gains > 0)))

# 2. All methods on the same 100,000 test paths --------------------------------
set.seed(2026)
coefs <- lsm_fit(simulate_paths(100000, p), p)     # LSM trained on separate paths
S <- simulate_paths(100000, p)
pay <- list(european  = european_payoff(S, p),
            textbook  = apply_policy(S, textbook_rule(p), p),
            lsm       = apply_policy(S, lsm_rule(coefs, p), p),
            foresight = foresight_payoff(S, p))
tab <- data.frame(
  method = c("European (hold to expiry)", "Textbook policy (Sec. 6.8)",
             "Longstaff-Schwartz", "Perfect foresight (upper bound)"),
  value_95ci = sapply(pay, function(x) fmt(summarise(x))))
cat("\n2) Same 100,000 test paths, sigma = 0.30  (European closed form:",
    sprintf("%.2f)\n", european_value(p)))
print(tab, row.names = FALSE)
cat(sprintf("   LSM - textbook (paired): %s\n", fmt(summarise(pay$lsm - pay$textbook))))
write.csv(tab, "figures/results_sigma_0.30.csv", row.names = FALSE)

# 3. Sensitivity to volatility, over the range where alpha < 0 -----------------
sigmas <- seq(0.10, 0.30, by = 0.025)
set.seed(1)
sens <- t(sapply(sigmas, function(s) {
  q <- modifyList(p, list(sigma = s))
  co <- lsm_fit(simulate_paths(50000, q), q)
  S <- simulate_paths(50000, q)
  bk <- apply_policy(S, textbook_rule(q), q)
  ls <- apply_policy(S, lsm_rule(co, q), q)
  d <- summarise(ls - bk)
  c(sigma = s, alpha = alpha_of(q), european = european_value(q),
    textbook = mean(bk), lsm = mean(ls), lsm_gain = d[["value"]],
    lsm_gain_lo = d[["lo"]], lsm_gain_hi = d[["hi"]])
}))
cat("\n3) Sensitivity to daily volatility (mu = -0.05)\n")
print(round(sens, 3), row.names = FALSE)
write.csv(round(sens, 4), "figures/volatility_sensitivity.csv", row.names = FALSE)

png("figures/volatility_sensitivity.png", width = 1700, height = 900, res = 200)
par(mar = c(4.5, 4.5, 2.5, 1))
matplot(sens[, "sigma"], sens[, c("lsm", "textbook", "european")], type = "b",
        pch = c(16, 17, 1), lty = 1, lwd = 2, col = c("darkgreen", "steelblue", "gray40"),
        xlab = expression("Daily volatility " * sigma),
        ylab = "Option value", main = "Option value vs. volatility (mu = -0.05, K = S0 = 100, N = 20 days)")
legend("topleft", c("Longstaff-Schwartz", "Textbook policy", "European (hold to expiry)"),
       col = c("darkgreen", "steelblue", "gray40"), pch = c(16, 17, 1), lwd = 2, bty = "n")
dev.off()

# 4. Convergence of the homework estimate --------------------------------------
png("figures/convergence.png", width = 1700, height = 800, res = 200)
k <- unique(round(exp(seq(log(200), log(n_sim), length.out = 300))))
run_mean <- cumsum(gains)[k] / k
run_se <- sapply(k, function(j) sd(gains[1:j]) / sqrt(j))
par(mar = c(4.5, 4.5, 2.5, 1))
plot(k, run_mean, log = "x", type = "n", ylim = c(25, 65), xaxt = "n",
     xlab = "Number of simulated paths (log scale)", ylab = "Estimated option value",
     main = "Convergence of the Monte Carlo estimate (textbook policy)")
polygon(c(k, rev(k)), c(run_mean - 1.96 * run_se, rev(run_mean + 1.96 * run_se)),
        col = adjustcolor("steelblue", 0.25), border = NA)
lines(k, run_mean, col = "steelblue", lwd = 2)
abline(h = book_hw["value"], lty = 2)
ticks <- c(200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000)
axis(1, at = ticks, labels = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
legend("topright", c("Running estimate", "95% confidence band", sprintf("Final: %.2f", book_hw["value"])),
       col = c("steelblue", adjustcolor("steelblue", 0.4), "black"),
       lwd = c(2, 8, 1), lty = c(1, 1, 2), bty = "n")
dev.off()
cat("\nFigures and tables saved in figures/\n")
