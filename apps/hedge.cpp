#include "option_pricer/hedging/delta_hedge.hpp"
#include "option_pricer/pricing/black_scholes.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void usage(const char* prog)
{
    std::cerr << "Usage: " << prog << " [options] [S K r sigma T]\n"
              << "  S K r sigma T     spot, strike, rate, implied vol, maturity in years\n"
              << "                    (default 100 100 0.05 0.20 1)\n"
              << "Options:\n"
              << "  --put             hedge a put (default: call)\n"
              << "  --long            we bought the option (default: short, we sold it)\n"
              << "  --real-vol X      realised vol of the paths (default: sigma)\n"
              << "  --mu X            real-world drift of the paths (default: r)\n"
              << "  --cost X          proportional transaction cost (default 0, e.g. 0.001 = 10 bps)\n"
              << "  --paths N         number of paths (default 10000)\n"
              << "Shows the hedged P&L for several rebalancing frequencies.\n";
}

} // namespace

int main(int argc, char** argv)
{
    op::HedgeParams params{op::OptionType::Call, 100.0, 0.05, 0.20, 1.0};
    double spot = 100.0;
    double mu = -1.0;
    double real_vol = -1.0;
    bool mu_set = false;
    bool real_vol_set = false;
    std::size_t n_paths = 10000;
    constexpr std::uint64_t seed = 42;

    try
    {
        std::vector<std::string> positional;

        for (int i = 1; i < argc; ++i)
        {
            const std::string arg = argv[i];
            const bool has_value = i + 1 < argc;

            if (arg == "--put")                         params.type = op::OptionType::Put;
            else if (arg == "--long")                   params.position = op::Position::Long;
            else if (arg == "--real-vol" && has_value)  { real_vol = std::stod(argv[++i]); real_vol_set = true; }
            else if (arg == "--mu" && has_value)        { mu = std::stod(argv[++i]); mu_set = true; }
            else if (arg == "--cost" && has_value)      params.transaction_cost = std::stod(argv[++i]);
            else if (arg == "--paths" && has_value)     n_paths = std::stoul(argv[++i]);
            else if (arg.rfind("--", 0) == 0)
            {
                usage(argv[0]);
                return EXIT_FAILURE;
            }
            else positional.push_back(arg);
        }

        if (positional.size() == 5)
        {
            spot            = std::stod(positional[0]);
            params.strike   = std::stod(positional[1]);
            params.rate     = std::stod(positional[2]);
            params.vol      = std::stod(positional[3]);
            params.maturity = std::stod(positional[4]);
        }
        else if (!positional.empty())
        {
            usage(argv[0]);
            return EXIT_FAILURE;
        }

        if (!mu_set) mu = params.rate;
        if (!real_vol_set) real_vol = params.vol;

        const bool is_short = params.position == op::Position::Short;
        const double n_options = is_short ? -1.0 : 1.0;

        const op::BSParams market{spot, params.strike, params.rate, params.vol, params.maturity};
        const op::BSParams market_real{spot, params.strike, params.rate, real_vol, params.maturity};
        const double premium = op::bs_price(params.type, market);
        const double vega = op::bs_greeks(params.type, market).vega;

        // Expected P&L from the vol gap: -n (BS(σ_imp) - BS(σ_real)) e^(rT).
        const double expected_mean = -n_options * (premium - op::bs_price(params.type, market_real))
                                     * std::exp(params.rate * params.maturity);

        std::cout << std::fixed << std::setprecision(4)
                  << (is_short ? "Short " : "Long ")
                  << (params.type == op::OptionType::Call ? "call" : "put") << " hedge: S=" << spot
                  << " K=" << params.strike << " r=" << params.rate << " T=" << params.maturity << '\n'
                  << "Implied vol " << params.vol << ", realised vol " << real_vol << ", mu " << mu
                  << ", cost " << params.transaction_cost << ", " << n_paths << " paths\n"
                  << "Premium " << (is_short ? "received: " : "paid: ") << premium << '\n'
                  << "Expected P&L from the vol gap (continuous hedge, no cost): " << expected_mean << "\n\n"
                  << std::setw(12) << "rebalancing" << std::setw(7) << "N"
                  << std::setw(11) << "mean P&L" << std::setw(11) << "std P&L"
                  << std::setw(12) << "theory std" << std::setw(11) << "costs"
                  << std::setw(11) << "min" << std::setw(11) << "max" << '\n';

        const struct { const char* label; std::size_t n; } frequencies[] = {
            {"quarterly", 4}, {"monthly", 12}, {"weekly", 52}, {"daily", 252}, {"4x daily", 1008},
        };

        for (const auto& f : frequencies)
        {
            const op::HedgeStats stats = op::simulate_hedge(params, spot, mu, real_vol,
                                                            f.n, n_paths, seed);

            // ATM approximation, valid when realised vol = implied vol:
            // std ≈ sqrt(π/4) * vega * σ / sqrt(N)
            const double theory = std::sqrt(std::numbers::pi / 4.0) * vega * params.vol
                                  / std::sqrt(static_cast<double>(f.n));

            std::cout << std::setw(12) << f.label << std::setw(7) << f.n
                      << std::setw(11) << stats.mean_pnl << std::setw(11) << stats.std_pnl
                      << std::setw(12) << theory << std::setw(11) << stats.mean_costs
                      << std::setw(11) << stats.min_pnl << std::setw(11) << stats.max_pnl << '\n';
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
