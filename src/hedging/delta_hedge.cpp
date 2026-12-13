#include "option_pricer/hedging/delta_hedge.hpp"
#include "option_pricer/pricing/black_scholes.hpp"
#include "option_pricer/simulation/gbm.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace op {

namespace {

BSParams market_at(const HedgeParams& params, double spot, double time_left)
{
    return BSParams{spot, params.strike, params.rate, params.vol, time_left, params.dividend};
}

} // namespace

HedgeResult delta_hedge(const HedgeParams& params, const std::vector<double>& path,
                        bool record_history)
{
    if (path.size() < 2)               throw std::invalid_argument("path needs at least 2 points");
    if (params.rebalance_every == 0)   throw std::invalid_argument("rebalance_every must be >= 1");
    if (!(params.maturity > 0.0))      throw std::invalid_argument("maturity must be > 0");

    validate_params(market_at(params, path[0], params.maturity));

    const std::size_t n_steps = path.size() - 1;
    const double dt = params.maturity / static_cast<double>(n_steps);
    const double growth_cash = std::exp(params.rate * dt);
    const double growth_shares = std::exp(params.dividend * dt);

    // t = 0: sell the option, buy Δ0 shares, the rest goes to the cash account.
    const BSParams market_0 = market_at(params, path[0], params.maturity);
    const double premium = bs_price(params.type, market_0);

    double shares = bs_greeks(params.type, market_0).delta;
    double cash = premium - shares * path[0];

    HedgeResult result{};
    result.premium = premium;
    result.n_rebalances = 0;

    if (record_history)
    {
        result.history.reserve(path.size());
        result.history.push_back({0.0, path[0], shares, cash, shares * path[0] + cash, premium});
    }

    for (std::size_t i = 1; i <= n_steps; ++i)
    {
        const double spot = path[i];
        const double time_left = std::max(params.maturity - static_cast<double>(i) * dt, 0.0);

        cash *= growth_cash;
        shares *= growth_shares;

        // No trade at T: the position is unwound against the payoff.
        if (i < n_steps && i % params.rebalance_every == 0)
        {
            const double new_shares = bs_greeks(params.type, market_at(params, spot, time_left)).delta;

            cash -= (new_shares - shares) * spot;
            shares = new_shares;
            ++result.n_rebalances;
        }

        if (record_history)
        {
            const double option_value = i < n_steps
                ? bs_price(params.type, market_at(params, spot, time_left))
                : payoff(params.type, spot, params.strike);

            result.history.push_back({static_cast<double>(i) * dt, spot, shares, cash,
                                      shares * spot + cash, option_value});
        }
    }

    const double s_t = path.back();
    result.pnl = shares * s_t + cash - payoff(params.type, s_t, params.strike);

    return result;
}

HedgeStats simulate_hedge(const HedgeParams& params, double spot, double real_drift,
                          double real_vol, std::size_t n_steps, std::size_t n_paths,
                          std::uint64_t seed)
{
    if (n_paths < 2) throw std::invalid_argument("n_paths must be >= 2");

    GBMSimulator simulator(GBMParams{spot, real_drift, real_vol, params.maturity, n_steps}, seed);

    HedgeStats stats{};
    stats.pnls.reserve(n_paths);

    for (std::size_t i = 0; i < n_paths; ++i)
    {
        const HedgeResult result = delta_hedge(params, simulator.simulate_path());

        stats.premium = result.premium;
        stats.pnls.push_back(result.pnl);
    }

    double sum = 0.0;

    for (double pnl : stats.pnls)
    {
        sum += pnl;
    }

    stats.mean_pnl = sum / static_cast<double>(n_paths);

    double sum_sq = 0.0;

    for (double pnl : stats.pnls)
    {
        sum_sq += (pnl - stats.mean_pnl) * (pnl - stats.mean_pnl);
    }

    stats.std_pnl = std::sqrt(sum_sq / static_cast<double>(n_paths - 1));
    stats.min_pnl = *std::min_element(stats.pnls.begin(), stats.pnls.end());
    stats.max_pnl = *std::max_element(stats.pnls.begin(), stats.pnls.end());

    return stats;
}

} // namespace op
