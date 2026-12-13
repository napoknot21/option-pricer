// Runs every experiment of the project and writes the results as CSV files,
// to be plotted by scripts/plot.py.
#include "option_pricer/hedging/delta_hedge.hpp"
#include "option_pricer/pricing/black_scholes.hpp"
#include "option_pricer/pricing/monte_carlo.hpp"
#include "option_pricer/simulation/gbm.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

// Reference setting used by every experiment.
constexpr double k_spot = 100.0;
constexpr double k_strike = 100.0;
constexpr double k_rate = 0.05;
constexpr double k_vol = 0.20;
constexpr double k_maturity = 1.0;
constexpr std::uint64_t k_seed = 42;

const op::HedgeParams k_short_call{op::OptionType::Call, k_strike, k_rate, k_vol, k_maturity};

std::ofstream open_csv(const fs::path& dir, const std::string& name, const std::string& header)
{
    const fs::path file = dir / name;
    std::ofstream out(file);

    if (!out) throw std::runtime_error("cannot write " + file.string());

    out.precision(10);
    out << header << '\n';
    std::cout << "  " << file.string() << '\n';

    return out;
}

/// 50 GBM paths, daily steps over one year.
void gbm_paths(const fs::path& dir)
{
    constexpr std::size_t n_paths = 50;
    constexpr std::size_t n_steps = 252;

    op::GBMSimulator sim(op::GBMParams{k_spot, k_rate, k_vol, k_maturity, n_steps}, k_seed);
    std::vector<std::vector<double>> paths;

    for (std::size_t i = 0; i < n_paths; ++i)
    {
        paths.push_back(sim.simulate_path());
    }

    std::string header = "t";

    for (std::size_t i = 0; i < n_paths; ++i)
    {
        header += ",path_" + std::to_string(i);
    }

    std::ofstream out = open_csv(dir, "gbm_paths.csv", header);

    for (std::size_t step = 0; step <= n_steps; ++step)
    {
        out << static_cast<double>(step) * sim.dt();

        for (const auto& path : paths)
        {
            out << ',' << path[step];
        }

        out << '\n';
    }
}

/// Monte Carlo price and confidence interval as the number of paths grows.
void mc_convergence(const fs::path& dir)
{
    const op::BSParams market{k_spot, k_strike, k_rate, k_vol, k_maturity};
    const double bs = op::bs_price(op::OptionType::Call, market);

    std::ofstream out = open_csv(dir, "mc_convergence.csv",
                                 "n_paths,mc_plain,ci_low_plain,ci_high_plain,"
                                 "mc_anti,ci_low_anti,ci_high_anti,bs");

    for (double n = 100.0; n <= 1.0e6 * 1.0001; n *= std::pow(10.0, 0.25))
    {
        const auto n_paths = static_cast<std::size_t>(std::round(n / 2.0) * 2.0);
        const op::MCResult plain = op::mc_price(op::OptionType::Call, market, n_paths, k_seed, false);
        const op::MCResult anti = op::mc_price(op::OptionType::Call, market, n_paths, k_seed, true);

        out << n_paths << ',' << plain.price << ',' << plain.ci_low << ',' << plain.ci_high << ','
            << anti.price << ',' << anti.ci_low << ',' << anti.ci_high << ',' << bs << '\n';
    }
}

/// Price and Greeks of a call and a put as a function of the spot.
void greeks_vs_spot(const fs::path& dir)
{
    std::ofstream out = open_csv(dir, "greeks_vs_spot.csv",
                                 "spot,call_price,put_price,call_delta,put_delta,gamma,vega,"
                                 "call_theta,put_theta,call_payoff,put_payoff");

    for (double s = 50.0; s <= 150.0 + 1e-9; s += 0.5)
    {
        const op::BSParams market{s, k_strike, k_rate, k_vol, k_maturity};
        const op::Greeks call = op::bs_greeks(op::OptionType::Call, market);
        const op::Greeks put = op::bs_greeks(op::OptionType::Put, market);

        out << s << ',' << op::bs_price(op::OptionType::Call, market) << ','
            << op::bs_price(op::OptionType::Put, market) << ',' << call.delta << ',' << put.delta << ','
            << call.gamma << ',' << call.vega << ',' << call.theta << ',' << put.theta << ','
            << op::payoff(op::OptionType::Call, s, k_strike) << ','
            << op::payoff(op::OptionType::Put, s, k_strike) << '\n';
    }
}

/// Day-by-day detail of one short call hedge.
void hedge_path(const fs::path& dir)
{
    op::GBMSimulator sim(op::GBMParams{k_spot, k_rate, k_vol, k_maturity, 252}, k_seed + 1);
    const op::HedgeResult result = op::delta_hedge(k_short_call, sim.simulate_path(), true);

    std::ofstream out = open_csv(dir, "hedge_path.csv",
                                 "t,spot,shares,cash,portfolio_value,option_value,pnl");

    for (const op::HedgeStep& step : result.history)
    {
        out << step.time << ',' << step.spot << ',' << step.shares << ',' << step.cash << ','
            << step.portfolio_value << ',' << step.option_value << ',' << step.pnl << '\n';
    }
}

/// Distribution of the hedge P&L for several rebalancing frequencies.
void pnl_by_frequency(const fs::path& dir)
{
    std::ofstream out = open_csv(dir, "pnl_by_frequency.csv", "n_steps,pnl");

    for (std::size_t n : {12, 52, 252})
    {
        const op::HedgeStats stats = op::simulate_hedge(k_short_call, k_spot, k_rate, k_vol,
                                                        n, 10000, k_seed);

        for (double pnl : stats.pnls)
        {
            out << n << ',' << pnl << '\n';
        }
    }
}

/// Mean and std of the P&L, long and short, when realised vol differs from implied vol.
void vol_mismatch(const fs::path& dir)
{
    const op::BSParams market{k_spot, k_strike, k_rate, k_vol, k_maturity};
    const double premium = op::bs_price(op::OptionType::Call, market);

    std::ofstream out = open_csv(dir, "vol_mismatch.csv",
                                 "real_vol,position,mean_pnl,std_pnl,theory");

    for (double real_vol = 0.10; real_vol <= 0.30 + 1e-9; real_vol += 0.02)
    {
        const op::BSParams market_real{k_spot, k_strike, k_rate, real_vol, k_maturity};
        const double gap = (premium - op::bs_price(op::OptionType::Call, market_real))
                           * std::exp(k_rate * k_maturity);

        for (op::Position position : {op::Position::Short, op::Position::Long})
        {
            op::HedgeParams params = k_short_call;
            params.position = position;

            const bool is_short = position == op::Position::Short;
            const op::HedgeStats stats = op::simulate_hedge(params, k_spot, k_rate, real_vol,
                                                            252, 2000, k_seed);

            out << real_vol << ',' << (is_short ? "short" : "long") << ','
                << stats.mean_pnl << ',' << stats.std_pnl << ',' << (is_short ? gap : -gap) << '\n';
        }
    }
}

/// Trade-off between hedging error and transaction costs.
void transaction_costs(const fs::path& dir)
{
    std::ofstream out = open_csv(dir, "transaction_costs.csv",
                                 "cost,n_steps,mean_pnl,std_pnl,mean_costs");

    for (double cost : {0.0, 0.0005, 0.001, 0.002})
    {
        for (std::size_t n : {4, 12, 26, 52, 126, 252, 504})
        {
            op::HedgeParams params = k_short_call;
            params.transaction_cost = cost;

            const op::HedgeStats stats = op::simulate_hedge(params, k_spot, k_rate, k_vol,
                                                            n, 2000, k_seed);

            out << cost << ',' << n << ',' << stats.mean_pnl << ',' << stats.std_pnl << ','
                << stats.mean_costs << '\n';
        }
    }
}

} // namespace

int main(int argc, char** argv)
{
    if (argc > 2)
    {
        std::cerr << "Usage: " << argv[0] << " [output_dir]   (default: data)\n";
        return EXIT_FAILURE;
    }

    const fs::path dir = argc == 2 ? argv[1] : "data";

    try
    {
        fs::create_directories(dir);
        std::cout << "Writing CSV files:\n";

        gbm_paths(dir);
        mc_convergence(dir);
        greeks_vs_spot(dir);
        hedge_path(dir);
        pnl_by_frequency(dir);
        vol_mismatch(dir);
        transaction_costs(dir);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
