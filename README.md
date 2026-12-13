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
./build/hedge 100 100 0.05 0.2 1 0.10 20000   # custom: S K r sigma T [mu [n_paths]]
```

## Layout

```
include/option_pricer/   public headers
src/                     implementation
apps/                    executables (CLI)
tests/                   unit tests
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

Delta hedging: the seller of the option holds Δ shares, rebalanced on a discrete grid and
financed by a cash account at rate r. The terminal P&L is centred on 0 and its standard
deviation decreases like 1/√N with the number of rebalancings N.
