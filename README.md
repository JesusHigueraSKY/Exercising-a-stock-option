# Early-Exercise Option Valuation with Monte Carlo

How much is it worth to hold a call option you can exercise at the end of any of the next 20 days,
when the stock is expected to drift **down**? This project prices it by Monte Carlo simulation and
asks a follow-up question: how good is the textbook exercise rule, compared with
**Longstaff–Schwartz least-squares Monte Carlo**, the standard industry method for American-style options?

**Main results**
- With the textbook rule the option is worth **43.60** (95% CI [43.08, 44.12], 100,000 paths), about 44% of the
  stock price, even though the expected price at expiry (≈ 90.5) is below the strike.
- Longstaff–Schwartz finds up to **~10% more value** than the textbook rule (σ = 0.20: 16.55 vs. 15.08),
  and the gain is statistically significant for every σ from 0.10 to 0.275.
- At σ = 0.30, the original case, the growth rate α is almost zero, early exercise barely matters and
  the textbook rule cannot be beaten significantly.

![Option value vs. volatility](figures/volatility_sensitivity.png)

## The problem
- Stock price follows a lognormal random walk: $S_n = S_0 \, e^{X_1 + \dots + X_n}$ with $X_i \sim N(\mu, \sigma^2)$,
  $\mu = -0.05$, $\sigma = 0.30$ (daily), $S_0 = K = 100$, $N = 20$ days. Exercising pays $S - K$.
- Let $\alpha = \mu + \sigma^2/2$, the growth rate of the expected price. If $\alpha \ge 0$, waiting until expiry is optimal
  and there is a closed form. Here $\alpha = -0.005 < 0$: the optimal rule is unknown, so we simulate.
  (Exercise 6.17 in Ross, *Simulation*.)

## Methods
| Method | Idea | Role |
|---|---|---|
| European | Exercise only at expiry (closed form) | Lower bound: value without early exercise |
| Textbook policy (Sec. 6.8) | With *m* days left, exercise if $S - K$ beats the expected payoff of waiting *i* days, for every *i* ≤ *m* | Original homework |
| Longstaff–Schwartz | Backward induction; regress realized future cash flows on functions of today's price to estimate the value of waiting | Industry benchmark |
| Perfect foresight | Exercise at each path's maximum | Loose upper bound |

To compare methods fairly, every policy is evaluated on the **same simulated paths** (common random
numbers) and the difference is measured path by path. Longstaff–Schwartz is fitted on a separate set
of training paths, so its estimate is the value of a real, implementable policy (no look-ahead bias).

## Results at σ = 0.30 (100,000 common test paths)
| Method | Value [95% CI] |
|---|---|
| European (hold to expiry) | 41.93 [40.81, 43.05] (closed form: 42.75) |
| Textbook policy | 43.72 [43.20, 44.24] |
| Longstaff–Schwartz | 43.87 [43.25, 44.48] |
| Perfect foresight (upper bound) | 109.29 [107.81, 110.76] |

Paired difference, Longstaff–Schwartz minus textbook: 0.15 [−0.20, 0.49], not significant.

**Why is the option worth so much with a negative drift?** The daily σ = 0.30 compounds to
σ√N ≈ 1.34 over 20 days, and the payoff is asymmetric: losses stop at zero while gains are unbounded.
Only 27.9% of paths end with a positive payoff, but when they do it averages 156.5.

![Convergence](figures/convergence.png)

## Run it
Requires R (base R only, no packages).
```bash
git clone https://github.com/JesusHigueraSKY/early-exercise-option-monte-carlo
cd early-exercise-option-monte-carlo
Rscript run_analysis.R      # all numbers and figures, about 30 seconds
```

## Repository
| File | What it does |
|---|---|
| `R/functions.R` | Price model, textbook rule, Longstaff–Schwartz and benchmarks |
| `run_analysis.R` | Reproduces every result; saves figures and tables in `figures/` |
| `figures/` | Plots and CSV tables of the results |

## Limitations
- No discounting or option premium, as in the original exercise.
- Longstaff–Schwartz uses a small basis (log-moneyness, its square and the textbook's best waiting value).
  With σ = 0.30 the payoff has very heavy tails, which makes the regression noisy.

## Team
Original homework with Josué Martínez and Ximena González (Tecnológico de Monterrey, Nov 2026).
Longstaff–Schwartz comparison and sensitivity analysis added afterwards.
