"""Plots the CSV files written by ./build/experiments.

Usage:
    python scripts/plot.py [--data DIR] [--out DIR]

Default: reads data/ and writes PNG files to plots/.
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

# Validated categorical palette, assigned in this fixed order.
BLUE = "#257de0"
ORANGE = "#f47230"
AQUA = "#00b894"
YELLOW = "#f2a600"
SERIES = [BLUE, ORANGE, AQUA, YELLOW]

INK = "#191919"
INK_2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
NEUTRAL = "#9c9c9c"

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.edgecolor": AXIS,
    "axes.labelcolor": INK_2,
    "axes.titlecolor": INK,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "xtick.color": INK_2,
    "ytick.color": INK_2,
    "legend.frameon": False,
    "legend.labelcolor": INK,
    "lines.linewidth": 2,
    "font.size": 10,
    "savefig.dpi": 150,
    "savefig.bbox": "tight",
})


def save(fig, out, name):
    path = out / name
    fig.savefig(path)
    plt.close(fig)
    print(f"  {path}")


def plot_gbm_paths(data, out):
    df = pd.read_csv(data / "gbm_paths.csv")
    paths = df.drop(columns="t")

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(df["t"], paths, color=BLUE, linewidth=0.8, alpha=0.35)
    ax.plot(df["t"], paths.mean(axis=1), color=ORANGE, label="Mean of the 50 paths")
    ax.plot(df["t"], 100 * np.exp(0.05 * df["t"]), color=INK, linestyle="--", linewidth=1.5,
            label="Expected value S0·e^(μt)")
    ax.set(title="50 simulated GBM paths (S0 = 100, μ = 5%, σ = 20%)",
           xlabel="Time (years)", ylabel="Price")
    ax.legend(loc="upper left")
    save(fig, out, "gbm_paths.png")


def plot_mc_convergence(data, out):
    df = pd.read_csv(data / "mc_convergence.csv")

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.fill_between(df["n_paths"], df["ci_low_plain"], df["ci_high_plain"],
                    color=BLUE, alpha=0.15, linewidth=0)
    ax.plot(df["n_paths"], df["mc_plain"], color=BLUE, marker="o", markersize=4,
            label="Plain Monte Carlo (± 95% CI)")
    ax.fill_between(df["n_paths"], df["ci_low_anti"], df["ci_high_anti"],
                    color=ORANGE, alpha=0.2, linewidth=0)
    ax.plot(df["n_paths"], df["mc_anti"], color=ORANGE, marker="s", markersize=4,
            label="Antithetic variates (± 95% CI)")
    ax.axhline(df["bs"].iloc[0], color=INK, linestyle="--", linewidth=1.5,
               label=f"Black-Scholes = {df['bs'].iloc[0]:.4f}")
    ax.set_xscale("log")
    ax.set(title="Monte Carlo convergence to the Black-Scholes price (ATM call)",
           xlabel="Number of paths (log scale)", ylabel="Call price")
    ax.legend()
    save(fig, out, "mc_convergence.png")


def plot_greeks(data, out):
    df = pd.read_csv(data / "greeks_vs_spot.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    ax = axes[0, 0]
    ax.plot(df["spot"], df["call_price"], color=BLUE, label="Call price")
    ax.plot(df["spot"], df["put_price"], color=ORANGE, label="Put price")
    ax.plot(df["spot"], df["call_payoff"], color=BLUE, linestyle=":", linewidth=1.5,
            label="Call payoff")
    ax.plot(df["spot"], df["put_payoff"], color=ORANGE, linestyle=":", linewidth=1.5,
            label="Put payoff")
    ax.set(title="Price vs payoff", ylabel="Value")
    ax.legend()

    ax = axes[0, 1]
    ax.plot(df["spot"], df["call_delta"], color=BLUE, label="Call delta")
    ax.plot(df["spot"], df["put_delta"], color=ORANGE, linestyle="--", label="Put delta")
    ax.axhline(0, color=AXIS, linewidth=1)
    ax.set(title="Delta: shares to hold to hedge", ylabel="Delta")
    ax.legend()

    ax = axes[1, 0]
    ax.plot(df["spot"], df["gamma"], color=AQUA)
    ax.set(title="Gamma (same for call and put)", ylabel="Gamma", xlabel="Spot")

    ax = axes[1, 1]
    ax.plot(df["spot"], df["vega"], color=AQUA)
    ax.set(title="Vega (same for call and put)", ylabel="Vega (per 1.00 of vol)", xlabel="Spot")

    for ax in axes.flat:
        ax.axvline(100, color=NEUTRAL, linewidth=1, linestyle="--")

    fig.suptitle("Black-Scholes price and Greeks vs spot (K = 100, r = 5%, σ = 20%, T = 1)",
                 color=INK, fontweight="bold")
    fig.tight_layout()
    save(fig, out, "greeks_vs_spot.png")


def plot_hedge_path(data, out):
    df = pd.read_csv(data / "hedge_path.csv")
    fig, axes = plt.subplots(3, 1, figsize=(9, 9), sharex=True)

    ax = axes[0]
    ax.plot(df["t"], df["spot"], color=BLUE)
    ax.axhline(100, color=NEUTRAL, linewidth=1, linestyle="--")
    ax.set(title="Underlying price (strike K = 100 dashed)", ylabel="Spot")

    ax = axes[1]
    ax.plot(df["t"], df["option_value"], color=BLUE, label="Option value (BS)")
    ax.plot(df["t"], df["portfolio_value"], color=ORANGE, linestyle="--",
            label="Hedge portfolio (shares + cash)")
    ax.set(title=f"The hedge portfolio replicates the option (final P&L = {df['pnl'].iloc[-1]:+.2f})",
           ylabel="Value")
    ax.legend()

    ax = axes[2]
    ax.plot(df["t"], df["shares"], color=AQUA, label="Shares held (= delta)")
    ax.set(title="Hedge position: shares held, rebalanced every day",
           ylabel="Shares", xlabel="Time (years)")
    ax.legend(loc="upper left")

    fig.suptitle("One short call, delta-hedged daily", color=INK, fontweight="bold")
    fig.tight_layout()
    save(fig, out, "hedge_path.png")

    fig, ax = plt.subplots(figsize=(9, 4))
    ax.plot(df["t"], df["pnl"], color=BLUE)
    ax.axhline(0, color=AXIS, linewidth=1)
    ax.set(title="Running P&L of the hedged short call (portfolio − option value)",
           xlabel="Time (years)", ylabel="P&L")
    save(fig, out, "hedge_path_pnl.png")


def plot_pnl_by_frequency(data, out):
    df = pd.read_csv(data / "pnl_by_frequency.csv")
    labels = {12: "Monthly (N = 12)", 52: "Weekly (N = 52)", 252: "Daily (N = 252)"}
    bins = np.linspace(-6, 6, 121)

    fig, ax = plt.subplots(figsize=(9, 5))

    for color, (n, group) in zip(SERIES, df.groupby("n_steps")):
        std = group["pnl"].std()
        ax.hist(group["pnl"], bins=bins, color=color, alpha=0.45, edgecolor="white",
                linewidth=0.3, label=f"{labels.get(n, n)}: std = {std:.2f}")

    ax.axvline(0, color=INK, linewidth=1)
    ax.set(title="Hedged short call P&L: more rebalancing, tighter distribution",
           xlabel="Final P&L (premium = 10.45)", ylabel="Number of paths (out of 10,000)")
    ax.legend()
    save(fig, out, "pnl_by_frequency.png")


def plot_vol_mismatch(data, out):
    df = pd.read_csv(data / "vol_mismatch.csv")

    fig, ax = plt.subplots(figsize=(9, 5))

    for color, marker, position in [(BLUE, "o", "short"), (ORANGE, "s", "long")]:
        g = df[df["position"] == position]
        ax.fill_between(g["real_vol"], g["mean_pnl"] - g["std_pnl"], g["mean_pnl"] + g["std_pnl"],
                        color=color, alpha=0.15, linewidth=0)
        ax.plot(g["real_vol"], g["mean_pnl"], color=color, marker=marker, markersize=6,
                label=f"{position.capitalize()} call, hedged (mean ± 1 std)")
        ax.plot(g["real_vol"], g["theory"], color=INK, linestyle=":", linewidth=1.2)

    ax.plot([], [], color=INK, linestyle=":", linewidth=1.2,
            label="Theory: ±(BS(σ_imp) − BS(σ_real))·e^(rT)")
    ax.axvline(0.20, color=NEUTRAL, linestyle="--", linewidth=1)
    ax.axhline(0, color=AXIS, linewidth=1)
    ax.text(0.203, ax.get_ylim()[1] * 0.9, "implied vol = 20%", color=INK_2)
    ax.text(0.105, 5.0, "calm market:\nseller wins", color=INK_2)
    ax.text(0.255, -5.3, "agitated market:\nbuyer wins", color=INK_2)
    ax.set(title="Realised vs implied vol: who wins?",
           xlabel="Realised volatility of the paths", ylabel="Final P&L")
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.05))
    ax.legend(loc="lower left")
    save(fig, out, "vol_mismatch.png")


def plot_transaction_costs(data, out):
    df = pd.read_csv(data / "transaction_costs.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    markers = ["o", "s", "^", "D"]

    for color, marker, (cost, g) in zip(SERIES, markers, df.groupby("cost")):
        label = "No cost" if cost == 0 else f"{cost * 1e4:.0f} bps"
        axes[0].plot(g["n_steps"], g["mean_pnl"], color=color, marker=marker, markersize=6, label=label)
        # Total risk: combines the average loss and the dispersion.
        rmse = np.sqrt(g["mean_pnl"] ** 2 + g["std_pnl"] ** 2)
        axes[1].plot(g["n_steps"], rmse, color=color, marker=marker, markersize=6, label=label)

    axes[0].axhline(0, color=AXIS, linewidth=1)
    axes[0].set(title="Average P&L: costs grow with frequency",
                xlabel="Rebalancings per year (log scale)", ylabel="Mean final P&L")
    axes[1].set(title="Total hedging error √(mean² + std²)",
                xlabel="Rebalancings per year (log scale)", ylabel="RMS P&L")

    for ax in axes:
        ax.set_xscale("log")
        ax.legend()

    fig.suptitle("Transaction costs vs hedging error (short ATM call)", color=INK, fontweight="bold")
    fig.tight_layout()
    save(fig, out, "transaction_costs.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=Path("data"), help="CSV directory (default: data)")
    parser.add_argument("--out", type=Path, default=Path("plots"), help="output directory (default: plots)")
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    print("Writing plots:")

    plot_gbm_paths(args.data, args.out)
    plot_mc_convergence(args.data, args.out)
    plot_greeks(args.data, args.out)
    plot_hedge_path(args.data, args.out)
    plot_pnl_by_frequency(args.data, args.out)
    plot_vol_mismatch(args.data, args.out)
    plot_transaction_costs(args.data, args.out)


if __name__ == "__main__":
    main()
