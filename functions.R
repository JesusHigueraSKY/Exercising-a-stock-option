# Early-exercise call option: model, exercise policies and pricing methods.
# Lognormal random walk: S_n = S_0 * exp(X_1 + ... + X_n), X_i ~ N(mu, sigma^2).
# The option can be exercised at the end of any of the next N days for S - K.

params <- list(mu = -0.05, sigma = 0.3, N = 20, K = 100, S0 = 100)

alpha_of <- function(p) p$mu + p$sigma^2 / 2   # growth rate of the expected price


# ---------------------------------------------------------------------------
# 1. Textbook policy (Ross, Simulation, Sec. 6.8): original homework code.
#    With m days left, exercise if P > K and, for every i = 1..m, exercising
#    now beats the expected payoff of waiting exactly i days and then deciding.
# ---------------------------------------------------------------------------
should_exercise <- function(m, P, p = params) {
  if (P <= p$K) return(FALSE)
  i <- 1:m
  b <- (i * p$mu - log(p$K / P)) / (p$sigma * sqrt(i))
  rhs <- p$K + P * exp(i * alpha_of(p)) * pnorm(p$sigma * sqrt(i) + b) - p$K * pnorm(b)
  all(P > rhs)
}

simulate_once <- function(p = params) {
  P <- p$S0
  for (m in p$N:1) {
    if (should_exercise(m, P, p)) return(P - p$K)
    P <- P * exp(rnorm(1, p$mu, p$sigma))
  }
  max(P - p$K, 0)
}

# Expected payoff of waiting i days then exercising if in the money, maximized
# over i = 1..m. Used by the textbook rule and as a regressor in Longstaff-Schwartz.
best_wait_value <- function(P, m, p = params) {
  i <- 1:m
  b <- outer(log(P / p$K), i * p$mu, "+") / rep(p$sigma * sqrt(i), each = length(P))
  v <- outer(P, exp(i * alpha_of(p))) * pnorm(b + rep(p$sigma * sqrt(i), each = length(P))) -
       p$K * pnorm(b)
  apply(v, 1, max)
}


# ---------------------------------------------------------------------------
# 2. Paths and policy evaluation on a common set of paths
# ---------------------------------------------------------------------------
# Price paths: n x (N + 1) matrix, column t + 1 is day t.
simulate_paths <- function(n, p = params) {
  X <- matrix(rnorm(n * p$N, p$mu, p$sigma), n, p$N)
  p$S0 * exp(cbind(0, t(apply(X, 1, cumsum))))
}

# Applies an exercise rule (function of prices and days left) to every path.
apply_policy <- function(S, rule, p = params) {
  N <- p$N
  payoff <- numeric(nrow(S))
  alive <- rep(TRUE, nrow(S))
  for (day in 0:(N - 1)) {
    S_t <- S[, day + 1]
    cand <- which(alive & S_t > p$K)
    if (length(cand) == 0) next
    ex <- cand[rule(S_t[cand], N - day, day)]
    payoff[ex] <- S_t[ex] - p$K
    alive[ex] <- FALSE
  }
  payoff[alive] <- pmax(S[alive, N + 1] - p$K, 0)
  payoff
}

textbook_rule <- function(p = params) {
  function(P, m, day) (P - p$K) > best_wait_value(P, m, p)   # same rule, vectorized
}

european_payoff <- function(S, p = params) pmax(S[, p$N + 1] - p$K, 0)

# European value in closed form: exercise only at expiry.
european_value <- function(p = params) {
  s <- p$sigma * sqrt(p$N)
  b <- (p$N * p$mu - log(p$K / p$S0)) / s
  p$S0 * exp(p$N * alpha_of(p)) * pnorm(s + b) - p$K * pnorm(b)
}

# Perfect foresight: exercise at each path's maximum. A loose upper bound.
foresight_payoff <- function(S, p = params) pmax(apply(S, 1, max) - p$K, 0)


# ---------------------------------------------------------------------------
# 3. Longstaff-Schwartz least-squares Monte Carlo
#    Backward induction: regress realized future cash flows on functions of
#    today's price (in-the-money paths only) to estimate the continuation value.
#    Fitted on training paths, then applied to fresh paths (no look-ahead bias).
# ---------------------------------------------------------------------------
lsm_basis <- function(P, m, p) {
  x <- log(P / p$K)
  cbind(1, x, x^2, best_wait_value(P, m, p))
}

lsm_fit <- function(S, p = params) {
  N <- p$N
  cash <- european_payoff(S, p)
  coefs <- vector("list", N)
  for (day in (N - 1):1) {
    S_t <- S[, day + 1]
    itm <- which(S_t > p$K)
    if (length(itm) < 50) next
    B <- lsm_basis(S_t[itm], N - day, p)
    cf <- lm.fit(B, cash[itm])$coefficients
    cf[is.na(cf)] <- 0
    ex <- (S_t[itm] - p$K) > B %*% cf
    cash[itm[ex]] <- S_t[itm[ex]] - p$K
    coefs[[day + 1]] <- cf
  }
  coefs
}

lsm_rule <- function(coefs, p = params) {
  function(P, m, day) {
    cf <- coefs[[day + 1]]
    if (is.null(cf)) return(rep(FALSE, length(P)))
    (P - p$K) > lsm_basis(P, m, p) %*% cf
  }
}

summarise <- function(x) {
  se <- sd(x) / sqrt(length(x))
  c(value = mean(x), se = se, lo = mean(x) - 1.96 * se, hi = mean(x) + 1.96 * se)
}
