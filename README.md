# Option Pricing & Dynamic Delta Hedging

A C++20 library that prices European options with Black-Scholes and Monte Carlo, then simulates
the **dynamic delta hedging** of an option position on thousands of paths. It measures how the
hedge performs with discrete rebalancing, transaction costs and a realised volatility that
differs from the implied one.

<p align="center">
  <img src="docs/img/hedge_path.png" width="640" alt="One short call delta-hedged daily: the hedge portfolio tracks the option value">
</p>

## Key results

All experiments use an at-the-money call: S0 = 100, K = 100, r = 5%, σ = 20%, T = 1 year
(Black-Scholes price **10.45**). Every number below can be reproduced with the commands in
[Build and run](#build-and-run).

### 1. Discrete hedging: the error shrinks like 1/√N

The seller receives the premium and holds Δ shares, rebalanced N times a year. In continuous
time the P&L would be exactly 0. In discrete time it is **centred on 0**, and its spread
follows the theoretical approximation √(π/4) · vega · σ / √N (`./build/hedge`, 10,000 paths):

| Rebalancing | N | Mean P&L | Std P&L | Theory |
|---|---:|---:|---:|---:|
| Quarterly | 4 | −0.00 | 3.21 | 3.33 |
| Monthly | 12 | 0.00 | 1.93 | 1.92 |
| Weekly | 52 | 0.00 | 0.96 | 0.92 |
| Daily | 252 | −0.00 | 0.43 | 0.42 |
| 4× daily | 1008 | −0.00 | 0.22 | 0.21 |

Hedging 4 times as often halves the error. Daily hedging leaves a typical error of about 4% of
the premium.

<p align="center">
  <img src="docs/img/pnl_by_frequency.png" width="640" alt="Histograms of the hedged P&L for monthly, weekly and daily rebalancing">
</p>

### 2. Realised vs implied volatility: who wins?

Delta hedging removes the directional risk, but it leaves the **volatility exposure**. If the
option is priced and hedged at σ_imp = 20% while the market actually moves at σ_real, then on
average:

```
E[P&L short] = (BS(σ_imp) − BS(σ_real)) · e^(rT)          E[P&L long] = −E[P&L short]
```

| Realised vol | Short call (simulated) | Theory | Long call (simulated) |
|---|---:|---:|---:|
| 10% (calm market) | **+3.81** | +3.83 | −3.81 |
| 30% (agitated market) | −4.01 | −3.97 | **+4.01** |

The seller of a hedged option (short gamma) wins when the market moves less than expected.
The buyer (long gamma) wins when it moves more. Without costs, the two P&Ls are exact
opposites on every path.

<p align="center">
  <img src="docs/img/vol_mismatch.png" width="640" alt="Mean P&L of hedged long and short calls versus realised volatility, with theory">
</p>

### 3. Transaction costs: there is an optimal frequency

Every trade pays a proportional cost on the traded notional. Costs grow like √N, while the
hedging error shrinks like 1/√N, so the total error √(mean² + std²) reaches a minimum:

| Cost per trade | Best frequency (out of 4 to 504 per year) | Total error at the optimum |
|---|---|---:|
| 0 | as often as possible | → 0 |
| 5 bps | ~504 per year | 0.51 |
| 10 bps | ~252 per year (daily) | 0.76 |
| 20 bps | ~126 per year | 1.10 |

The more expensive the trades, the less often you should rebalance.

<p align="center">
  <img src="docs/img/transaction_costs.png" width="800" alt="Mean P&L and total hedging error versus rebalancing frequency for several cost levels">
</p>

### 4. The pricers agree

The Monte Carlo pricer converges to the closed-form price within its 95% confidence interval.
Antithetic variates reduce the error at no extra cost. With 1,000,000 paths, MC gives
10.4499 (standard error 0.0104) against 10.4506 for Black-Scholes.

<p align="center">
  <img src="docs/img/mc_convergence.png" width="640" alt="Monte Carlo price and confidence interval converging to the Black-Scholes price">
</p>

## Model

**Black-Scholes-Merton** with continuous dividend yield q:

```
d1 = [ln(S/K) + (r − q + σ²/2)·T] / (σ√T)
d2 = d1 − σ√T

Call = S·e^(−qT)·N(d1) − K·e^(−rT)·N(d2)
Put  = K·e^(−rT)·N(−d2) − S·e^(−qT)·N(−d1)
```

Greeks in closed form: delta, gamma, vega (per 1.00 vol), theta (per year), rho (per 1.00 rate).

<p align="center">
  <img src="docs/img/greeks_vs_spot.png" width="720" alt="Call and put price, delta, gamma and vega versus spot">
</p>

**Paths** follow a geometric Brownian motion, simulated with the exact log-normal scheme
(no discretisation error):

```
S(t + dt) = S(t) · exp((μ − σ²/2)·dt + σ·√dt·Z),   Z ~ N(0, 1)
```

**Delta hedging.** For a position of n options (n = −1 short, +1 long), the hedge holds −n·Δ
shares and a cash account:

```
t = 0       cash = −n·V0 − shares·S0 − cost
each step   cash ×= e^(r·dt),  shares ×= e^(q·dt)          (interest, reinvested dividends)
rebalance   cash −= (new − shares)·S + cost,  shares = new   (new = −n·Δ)
t = T       P&L = shares·S_T + cash + n·payoff(S_T)
```

## Build and run

Requires CMake ≥ 3.20 and a C++20 compiler. Plotting needs Python with matplotlib and pandas.

```bash
cmake -B build
```
```bash
cmake --build build -j
```
```bash
ctest --test-dir build
```

**Pricer**: price and Greeks, plus a Monte Carlo cross-check.

```bash
./build/pricer                              # S=100 K=100 r=5% σ=20% T=1
```
```bash
./build/pricer 42 40 0.1 0.2 0.5            # S K r sigma T [q]
```

**Hedging**: P&L statistics for several rebalancing frequencies.

```bash
./build/hedge                               # short call, realised vol = implied vol
```
```bash
./build/hedge --long --real-vol 0.30        # long call in an agitated market
```
```bash
./build/hedge --put --cost 0.001            # short put, 10 bps per trade
```

Options: `--put`, `--long`, `--real-vol X`, `--mu X`, `--cost X`, `--paths N`, and the
positional `S K r sigma T`.

**Experiments and plots**: reproduce every result above.

```bash
./build/experiments                         # writes data/*.csv (~3 s)
```
```bash
python scripts/plot.py                      # writes plots/*.png
```

## Project layout

```
.
├── apps/
│   ├── main.cpp                  # pricer: price, Greeks, Monte Carlo cross-check
│   ├── hedge.cpp                 # hedge: P&L vs rebalancing frequency
│   └── experiments.cpp           # experiments: writes data/*.csv
├── data/                         # CSV results, generated by ./build/experiments
├── docs/
│   └── img/                      # figures used in this README
├── include/
│   └── option_pricer/            # public headers
│       ├── hedging/
│       │   └── delta_hedge.hpp
│       ├── pricing/
│       │   ├── black_scholes.hpp
│       │   ├── monte_carlo.hpp
│       │   └── option.hpp
│       └── simulation/
│           └── gbm.hpp
├── scripts/
│   └── plot.py                   # data/*.csv -> plots/*.png
├── src/                          # implementation
│   ├── hedging/
│   │   └── delta_hedge.cpp
│   ├── pricing/
│   │   ├── black_scholes.cpp
│   │   └── monte_carlo.cpp
│   └── simulation/
│       └── gbm.cpp
├── tests/                        # unit tests (no external framework)
│   ├── test_black_scholes.cpp
│   ├── test_delta_hedge.cpp
│   ├── test_gbm.cpp
│   ├── test_monte_carlo.cpp
│   └── test_utils.hpp
├── CMakeLists.txt
└── README.md
```

## Testing

Four test suites run with `ctest`:

- **Black-Scholes**: reference prices, put-call parity, every Greek against finite differences.
- **GBM**: path shape, reproducibility, and the distribution of S(T) (mean and variance of ln S).
- **Monte Carlo**: convergence to Black-Scholes, confidence interval, 1/√n error scaling,
  variance reduction.
- **Delta hedging**: one-step cases computed by hand, mean P&L of 0, the 1/√N law, the
  realised vs implied vol formula, long = −short, transaction costs.

## Limitations

- Constant volatility and rates: no volatility smile, no stochastic volatility, no jumps.
- European options only.
- Transaction costs are proportional. There is no bid-ask spread on the option itself and no
  market impact.
- Paths are simulated. Hedging on historical prices would only need a CSV loader, since
  `delta_hedge()` accepts any price path.
