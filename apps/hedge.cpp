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

namespace {

void usage(const char* prog)
{
    std::cerr << "Usage: " << prog << " [S K r sigma T [mu [n_paths]]]\n"
              << "  S        spot price\n"
              << "  K        strike\n"
              << "  r        risk-free rate      (e.g. 0.05)\n"
              << "  sigma    volatility          (e.g. 0.20), used for pricing and paths\n"
              << "  T        maturity in years   (e.g. 1.0)\n"
              << "  mu       real-world drift    (optional, default r)\n"
              << "  n_paths  number of paths     (optional, default 10000)\n"
              << "Hedges a short call and shows the P&L for several rebalancing frequencies.\n";
}

} // namespace

int main(int argc, char** argv)
{
    op::HedgeParams params{op::OptionType::Call, 100.0, 0.05, 0.20, 1.0};
    double spot = 100.0;
    double mu = params.rate;
    std::size_t n_paths = 10000;
    constexpr std::uint64_t seed = 42;

    try
    {
        if (argc >= 6 && argc <= 8)
        {
            spot            = std::stod(argv[1]);
            params.strike   = std::stod(argv[2]);
            params.rate     = std::stod(argv[3]);
            params.vol      = std::stod(argv[4]);
            params.maturity = std::stod(argv[5]);
            mu = argc >= 7 ? std::stod(argv[6]) : params.rate;
            if (argc == 8) n_paths = std::stoul(argv[7]);
        }
        else if (argc != 1)
        {
            usage(argv[0]);
            return EXIT_FAILURE;
        }

        const op::BSParams market{spot, params.strike, params.rate, params.vol, params.maturity};
        const double vega = op::bs_greeks(params.type, market).vega;

        std::cout << std::fixed << std::setprecision(4)
                  << "Short call hedge: S=" << spot << " K=" << params.strike << " r=" << params.rate
                  << " sigma=" << params.vol << " T=" << params.maturity << " mu=" << mu
                  << ", " << n_paths << " paths\n"
                  << "Premium received: " << op::bs_price(params.type, market) << "\n\n"
                  << std::setw(14) << "rebalancing" << std::setw(8) << "N"
                  << std::setw(12) << "mean P&L" << std::setw(12) << "std P&L"
                  << std::setw(12) << "theory std" << std::setw(12) << "min"
                  << std::setw(12) << "max" << '\n';

        const struct { const char* label; std::size_t n; } frequencies[] = {
            {"quarterly", 4}, {"monthly", 12}, {"weekly", 52}, {"daily", 252}, {"4x daily", 1008},
        };

        for (const auto& f : frequencies)
        {
            const op::HedgeStats stats = op::simulate_hedge(params, spot, mu, params.vol,
                                                            f.n, n_paths, seed);

            // ATM approximation: std ≈ sqrt(π/4) * vega * σ / sqrt(N)
            const double theory = std::sqrt(std::numbers::pi / 4.0) * vega * params.vol
                                  / std::sqrt(static_cast<double>(f.n));

            std::cout << std::setw(14) << f.label << std::setw(8) << f.n
                      << std::setw(12) << stats.mean_pnl << std::setw(12) << stats.std_pnl
                      << std::setw(12) << theory << std::setw(12) << stats.min_pnl
                      << std::setw(12) << stats.max_pnl << '\n';
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
