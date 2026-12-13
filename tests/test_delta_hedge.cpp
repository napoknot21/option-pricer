// Tests for dynamic delta hedging.
#include "option_pricer/hedging/delta_hedge.hpp"
#include "option_pricer/pricing/black_scholes.hpp"
#include "option_pricer/simulation/gbm.hpp"

#include "test_utils.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

using op::BSParams;
using op::HedgeParams;
using op::HedgeResult;
using op::HedgeStats;
using op::OptionType;

namespace
{

const HedgeParams k_call{OptionType::Call, 100.0, 0.05, 0.20, 1.0};
const HedgeParams k_put{OptionType::Put, 100.0, 0.05, 0.20, 1.0};

void test_one_step_by_hand()
{
    // One step, no rebalancing: buy Δ0 at t = 0 and hold until T.
    const std::vector<double> path{100.0, 105.0};
    const HedgeResult result = op::delta_hedge(k_call, path);

    const BSParams market{100.0, 100.0, 0.05, 0.20, 1.0};
    const double premium = op::bs_price(OptionType::Call, market);
    const double delta = op::bs_greeks(OptionType::Call, market).delta;
    const double cash_t = (premium - delta * 100.0) * std::exp(0.05);
    const double expected = delta * 105.0 + cash_t - 5.0;

    CHECK_CLOSE(result.premium, premium, 1e-12);
    CHECK_CLOSE(result.pnl, expected, 1e-10);
    CHECK(result.n_rebalances == 0);
}

void test_history_is_consistent()
{
    op::GBMSimulator sim(op::GBMParams{100.0, 0.05, 0.2, 1.0, 52}, 3);
    const std::vector<double> path = sim.simulate_path();
    const HedgeResult result = op::delta_hedge(k_call, path, true);

    CHECK(result.history.size() == path.size());
    CHECK(result.n_rebalances == 51);

    // At t = 0 the portfolio is worth exactly the premium.
    CHECK_CLOSE(result.history.front().portfolio_value, result.premium, 1e-12);
    CHECK_CLOSE(result.history.front().option_value, result.premium, 1e-12);

    // At T the P&L is portfolio - payoff.
    const op::HedgeStep& last = result.history.back();
    CHECK_CLOSE(last.time, 1.0, 1e-12);
    CHECK_CLOSE(last.portfolio_value - last.option_value, result.pnl, 1e-10);

    // The hedge tracks the option: the gap stays small along the path.
    double max_gap = 0.0;

    for (const auto& step : result.history)
    {
        max_gap = std::max(max_gap, std::abs(step.portfolio_value - step.option_value));
    }

    CHECK(max_gap < 2.0);
}

void test_mean_pnl_is_zero()
{
    // When the paths drift at μ = r (risk-neutral), the P&L is centred on 0.
    for (const HedgeParams& params : {k_call, k_put})
    {
        const HedgeStats stats = op::simulate_hedge(params, 100.0, 0.05, 0.20, 52, 20000, 17);
        const double std_error = stats.std_pnl / std::sqrt(20000.0);

        CHECK_CLOSE(stats.mean_pnl, 0.0, 4.0 * std_error);
    }
}

void test_drift_bias_vanishes()
{
    // When μ != r, discrete hedging has a small bias of order 1 / N:
    // 4x more rebalancing divides it by about 4, so it vanishes in continuous time.
    const HedgeStats coarse = op::simulate_hedge(k_call, 100.0, -0.10, 0.20, 13, 50000, 17);
    const HedgeStats fine = op::simulate_hedge(k_call, 100.0, -0.10, 0.20, 52, 50000, 17);

    CHECK(std::abs(fine.mean_pnl) < std::abs(coarse.mean_pnl));
    CHECK_CLOSE(fine.mean_pnl / coarse.mean_pnl, 0.25, 0.1);
}

void test_call_and_put_have_same_pnl()
{
    // Put = Call - S e^(-qT) + K e^(-rT): the linear part is hedged exactly,
    // so the call and put hedges have the same P&L on every path.
    const HedgeStats call = op::simulate_hedge(k_call, 100.0, 0.10, 0.20, 52, 100, 4);
    const HedgeStats put = op::simulate_hedge(k_put, 100.0, 0.10, 0.20, 52, 100, 4);

    double max_diff = 0.0;

    for (std::size_t i = 0; i < call.pnls.size(); ++i)
    {
        max_diff = std::max(max_diff, std::abs(call.pnls[i] - put.pnls[i]));
    }

    CHECK(max_diff < 1e-9);
}

void test_std_decreases_with_frequency()
{
    // 4x more rebalancing should roughly halve the P&L std (1 / sqrt(N) law).
    const HedgeStats weekly = op::simulate_hedge(k_call, 100.0, 0.05, 0.20, 52, 20000, 21);
    const HedgeStats daily = op::simulate_hedge(k_call, 100.0, 0.05, 0.20, 208, 20000, 21);

    CHECK(daily.std_pnl < weekly.std_pnl);
    CHECK_CLOSE(daily.std_pnl / weekly.std_pnl, 0.5, 0.05);
}

void test_theoretical_std()
{
    // Approximation for an ATM option (Derman & Kamal / Bertsimas, Kogan & Lo):
    // std(P&L) ≈ sqrt(π / 4) * vega * σ / sqrt(N)
    const std::size_t n = 252;
    const HedgeStats stats = op::simulate_hedge(k_call, 100.0, 0.05, 0.20, n, 20000, 5);
    const double vega = op::bs_greeks(OptionType::Call, BSParams{100.0, 100.0, 0.05, 0.20, 1.0}).vega;
    const double approx = std::sqrt(std::numbers::pi / 4.0) * vega * 0.20 / std::sqrt(static_cast<double>(n));

    CHECK_CLOSE(stats.std_pnl / approx, 1.0, 0.15);
}

void test_rebalance_every()
{
    // Rebalancing every 4 steps on a daily path ~ rebalancing every step on a 4x coarser path.
    HedgeParams every_4 = k_call;
    every_4.rebalance_every = 4;

    const HedgeStats fine_every_4 = op::simulate_hedge(every_4, 100.0, 0.05, 0.20, 208, 20000, 8);
    const HedgeStats coarse = op::simulate_hedge(k_call, 100.0, 0.05, 0.20, 52, 20000, 8);

    CHECK_CLOSE(fine_every_4.std_pnl / coarse.std_pnl, 1.0, 0.1);

    // Never rebalancing (static hedge) is much worse than rebalancing.
    HedgeParams never = k_call;
    never.rebalance_every = 1000;

    const HedgeStats static_hedge = op::simulate_hedge(never, 100.0, 0.05, 0.20, 52, 20000, 8);

    CHECK(static_hedge.std_pnl > 3.0 * coarse.std_pnl);
}

void test_long_is_mirror_of_short()
{
    // Without costs, the buyer's hedged P&L is exactly minus the seller's, path by path.
    HedgeParams long_call = k_call;
    long_call.position = op::Position::Long;

    const HedgeStats short_stats = op::simulate_hedge(k_call, 100.0, 0.08, 0.25, 52, 200, 12);
    const HedgeStats long_stats = op::simulate_hedge(long_call, 100.0, 0.08, 0.25, 52, 200, 12);

    double max_diff = 0.0;

    for (std::size_t i = 0; i < short_stats.pnls.size(); ++i)
    {
        max_diff = std::max(max_diff, std::abs(short_stats.pnls[i] + long_stats.pnls[i]));
    }

    CHECK(max_diff < 1e-9);
}

void test_long_one_step_by_hand()
{
    // Buy the call, short Δ0 shares, hold until T and receive the payoff.
    HedgeParams long_call = k_call;
    long_call.position = op::Position::Long;

    const HedgeResult result = op::delta_hedge(long_call, std::vector<double>{100.0, 105.0});

    const BSParams market{100.0, 100.0, 0.05, 0.20, 1.0};
    const double premium = op::bs_price(OptionType::Call, market);
    const double delta = op::bs_greeks(OptionType::Call, market).delta;
    const double cash_t = (-premium + delta * 100.0) * std::exp(0.05);
    const double expected = -delta * 105.0 + cash_t + 5.0;

    CHECK_CLOSE(result.pnl, expected, 1e-10);
}

void test_vol_mismatch()
{
    // Hedging at σ_imp while the market realises σ_real gives, on average,
    // the price difference: E[P&L short] ≈ (BS(σ_imp) - BS(σ_real)) e^(rT).
    HedgeParams long_call = k_call;
    long_call.position = op::Position::Long;

    for (double real_vol : {0.10, 0.30})
    {
        const BSParams market_real{100.0, 100.0, 0.05, real_vol, 1.0};
        const BSParams market_imp{100.0, 100.0, 0.05, 0.20, 1.0};
        const double theory = (op::bs_price(OptionType::Call, market_imp)
                               - op::bs_price(OptionType::Call, market_real)) * std::exp(0.05);

        const HedgeStats short_stats = op::simulate_hedge(k_call, 100.0, 0.05, real_vol, 252, 5000, 31);
        const HedgeStats long_stats = op::simulate_hedge(long_call, 100.0, 0.05, real_vol, 252, 5000, 31);

        CHECK_CLOSE(short_stats.mean_pnl / theory, 1.0, 0.03);
        CHECK_CLOSE(long_stats.mean_pnl / theory, -1.0, 0.03);
    }

    // Short gamma wins in a calm market, long gamma wins in an agitated one.
    CHECK(op::simulate_hedge(k_call, 100.0, 0.05, 0.10, 52, 1000, 1).mean_pnl > 0.0);
    CHECK(op::simulate_hedge(long_call, 100.0, 0.05, 0.30, 52, 1000, 1).mean_pnl > 0.0);
}

void test_initial_transaction_cost()
{
    // One step, no rebalancing: only the initial trade pays c |Δ0| S0, which then accrues interest.
    HedgeParams with_cost = k_call;
    with_cost.transaction_cost = 0.001;

    const std::vector<double> path{100.0, 97.0};
    const HedgeResult free = op::delta_hedge(k_call, path);
    const HedgeResult costly = op::delta_hedge(with_cost, path);

    const double delta = op::bs_greeks(OptionType::Call, BSParams{100.0, 100.0, 0.05, 0.20, 1.0}).delta;
    const double cost = 0.001 * delta * 100.0;

    CHECK_CLOSE(costly.transaction_costs, cost, 1e-12);
    CHECK_CLOSE(free.pnl - costly.pnl, cost * std::exp(0.05), 1e-10);
}

void test_costs_grow_with_frequency()
{
    // Costs are paid on every rebalancing: they grow roughly like sqrt(N),
    // and they make both the long and the short side lose money on average.
    HedgeParams with_cost = k_call;
    with_cost.transaction_cost = 0.002;

    const HedgeStats weekly = op::simulate_hedge(with_cost, 100.0, 0.05, 0.20, 52, 5000, 2);
    const HedgeStats daily = op::simulate_hedge(with_cost, 100.0, 0.05, 0.20, 208, 5000, 2);

    CHECK(daily.mean_costs > weekly.mean_costs);
    CHECK_CLOSE(daily.mean_costs / weekly.mean_costs, 2.0, 0.3);
    CHECK(daily.mean_pnl < 0.0);

    with_cost.position = op::Position::Long;
    CHECK(op::simulate_hedge(with_cost, 100.0, 0.05, 0.20, 208, 5000, 2).mean_pnl < 0.0);
}

void test_running_pnl()
{
    HedgeParams with_cost = k_put;
    with_cost.transaction_cost = 0.001;
    with_cost.position = op::Position::Long;

    op::GBMSimulator sim(op::GBMParams{100.0, 0.05, 0.2, 1.0, 20}, 6);
    const HedgeResult result = op::delta_hedge(with_cost, sim.simulate_path(), true);

    // Running P&L starts at minus the initial cost and ends at the final P&L.
    CHECK_CLOSE(result.history.front().pnl, -0.001 * std::abs(result.history.front().shares) * 100.0, 1e-12);
    CHECK_CLOSE(result.history.back().pnl, result.pnl, 1e-10);
}

void test_reproducibility()
{
    const HedgeStats a = op::simulate_hedge(k_call, 100.0, 0.05, 0.20, 20, 100, 99);
    const HedgeStats b = op::simulate_hedge(k_call, 100.0, 0.05, 0.20, 20, 100, 99);

    CHECK(a.pnls == b.pnls);
}

void test_invalid_inputs()
{
    const std::vector<double> path{100.0, 101.0};
    HedgeParams bad = k_call;

    CHECK_THROWS(op::delta_hedge(k_call, std::vector<double>{100.0}));

    bad.rebalance_every = 0;
    CHECK_THROWS(op::delta_hedge(bad, path));

    bad = k_call;
    bad.maturity = 0.0;
    CHECK_THROWS(op::delta_hedge(bad, path));

    bad = k_call;
    bad.vol = 0.0;
    CHECK_THROWS(op::delta_hedge(bad, path));

    bad = k_call;
    bad.transaction_cost = -0.001;
    CHECK_THROWS(op::delta_hedge(bad, path));

    CHECK_THROWS(op::simulate_hedge(k_call, 100.0, 0.05, 0.20, 10, 1, 1));
}

} // namespace

int main()
{
    test_one_step_by_hand();
    test_history_is_consistent();
    test_mean_pnl_is_zero();
    test_drift_bias_vanishes();
    test_call_and_put_have_same_pnl();
    test_std_decreases_with_frequency();
    test_theoretical_std();
    test_rebalance_every();
    test_long_is_mirror_of_short();
    test_long_one_step_by_hand();
    test_vol_mismatch();
    test_initial_transaction_cost();
    test_costs_grow_with_frequency();
    test_running_pnl();
    test_reproducibility();
    test_invalid_inputs();

    return test::summary();
}
