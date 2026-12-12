# Option Pricing & Dynamic Delta Hedging

C++20 library for pricing European options and simulating dynamic delta hedging.

## Build

Requires CMake ≥ 3.20 and a C++20 compiler.

```sh
cmake -B build                 # configure (Release by default)
cmake --build build -j         # compile
ctest --test-dir build         # run tests
./build/pricer                 # demo: S=100 K=100 r=5% σ=20% T=1
./build/pricer 42 40 0.1 0.2 0.5        # custom: S K r sigma T [q]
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
d1 = [ln(S/K) + (r − q + σ²/2)·T] / (σ√T)        d2 = d1 − σ√T
Call = S·e^(−qT)·N(d1) − K·e^(−rT)·N(d2)
Put  = K·e^(−rT)·N(−d2) − S·e^(−qT)·N(−d1)
```

Greeks (closed form): delta, gamma, vega (per 1.00 vol), theta (per year), rho (per 1.00 rate).

## Roadmap

- [x] **Phase 1: foundation + Black-Scholes.** Build system, pricer, Greeks, tests (reference values, put-call parity, finite differences).
- [ ] **Phase 2: simulation.** GBM path generator (seeded), Monte Carlo pricer checked against the closed form.
- [ ] **Phase 3: delta hedging.** Replicating portfolio, rebalancing every N steps, terminal P&L.
- [ ] **Phase 4: experiments.** Rebalancing frequency, transaction costs, realised vs implied vol, CSV export.
- [ ] **Phase 5: analysis & docs.** Plots (Python), results write-up.
