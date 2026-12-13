# Option Pricing & Dynamic Delta Hedging

C++20 library for pricing European options and simulating dynamic delta hedging.

## Build

Requires CMake ≥ 3.20 and a C++20 compiler.

```sh
cmake -B build                 # configure (Release by default)
```

```bash
cmake --build build -j         # compile
```

```bash
ctest --test-dir build         # run tests
```

```bash
./build/pricer                 # demo: S=100 K=100 r=5% σ=20% T=1
```
```bash
./build/pricer 42 40 0.1 0.2 0.5        # custom: S K r sigma T [q]
```

```bash
./build/hedge                  # delta hedging P&L vs rebalancing frequency
```
```bash
./build/hedge --long --real-vol 0.30          # options: --put --long --real-vol X --mu X --cost X --paths N
```

```bash
./build/experiments            # run every experiment, write CSV files to data/
```
```bash
python scripts/plot.py         # plot data/*.csv to plots/*.png (needs matplotlib, pandas)
```

## Layout

```
include/option_pricer/   public headers
src/                     implementation
apps/                    executables (CLI)
tests/                   unit tests
scripts/                 plotting (Python)
```

## Model

Black-Scholes-Merton with continuous dividend yield `q`:

```
d1 = [ln(S/K) + (r − q + σ²/2)·T] / (σ√T)
d2 = d1 − σ√T

Call = S·e^(−qT)·N(d1) − K·e^(−rT)·N(d2)
Put  = K·e^(−rT)·N(−d2) − S·e^(−qT)·N(−d1)
```

Greeks (closed form): delta, gamma, vega (per 1.00 vol), theta (per year), rho (per 1.00 rate).


Monte Carlo pricer: exact sampling of S(T) under the risk-neutral GBM, with antithetic variates,
standard error and 95% confidence interval. Used to cross-check the closed form.

Delta hedging: a long or short option position is hedged with the opposite delta in shares,
rebalanced on a discrete grid and financed by a cash account at rate r, with optional
proportional transaction costs. With realised vol equal to implied vol, the terminal P&L is
centred on 0 and its standard deviation decreases like 1/√N with the number of rebalancings N.
When realised vol differs from implied vol, the expected P&L of the short side is
(BS(σ_imp) − BS(σ_real))·e^(rT), and the long side gets the opposite.
