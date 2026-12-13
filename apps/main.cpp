#include "option_pricer/pricing/black_scholes.hpp"
#include "option_pricer/pricing/monte_carlo.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void usage(const char* prog)
{
    std::cerr << "Usage: " << prog << " [S K r sigma T [q]]\n"
              << "  S      spot price\n"
              << "  K      strike\n"
              << "  r      risk-free rate      (e.g. 0.05)\n"
              << "  sigma  volatility          (e.g. 0.20)\n"
              << "  T      maturity in years   (e.g. 1.0)\n"
              << "  q      dividend yield      (optional, default 0)\n"
              << "Without arguments, runs S=100 K=100 r=0.05 sigma=0.2 T=1.\n";
}

void print(const char* label, op::OptionType type, const op::BSParams& p)
{
    const double price = op::bs_price(type, p);
    const op::Greeks g = op::bs_greeks(type, p);

    std::cout << std::setw(5) << label
              << std::setw(12) << price
              << std::setw(12) << g.delta
              << std::setw(12) << g.gamma
              << std::setw(12) << g.vega
              << std::setw(12) << g.theta
              << std::setw(12) << g.rho << '\n';
}

void print_mc(const char* label, op::OptionType type, const op::BSParams& p)
{
    constexpr std::size_t n_paths = 1000000;
    constexpr std::uint64_t seed = 42;

    const double bs = op::bs_price(type, p);
    const op::MCResult mc = op::mc_price(type, p, n_paths, seed);

    std::cout << std::setw(5) << label
              << std::setw(12) << bs
              << std::setw(12) << mc.price
              << std::setw(12) << mc.std_error
              << "   [" << mc.ci_low << ", " << mc.ci_high << "]\n";
}

} // namespace

int main(int argc, char** argv)
{
    op::BSParams p{100.0, 100.0, 0.05, 0.20, 1.0};

    try
    {
        if (argc == 6 || argc == 7)
        {
            p.spot     = std::stod(argv[1]);
            p.strike   = std::stod(argv[2]);
            p.rate     = std::stod(argv[3]);
            p.vol      = std::stod(argv[4]);
            p.maturity = std::stod(argv[5]);
            if (argc == 7) p.dividend = std::stod(argv[6]);
        } 
        else if (argc != 1)
        {
            usage(argv[0]);
            return EXIT_FAILURE;
        }

        std::cout << std::fixed << std::setprecision(6)
                  << "S=" << p.spot << " K=" << p.strike << " r=" << p.rate
                  << " sigma=" << p.vol << " T=" << p.maturity << " q=" << p.dividend << "\n\n"
                  << std::setw(5) << "" << std::setw(12) << "price" << std::setw(12) << "delta"
                  << std::setw(12) << "gamma" << std::setw(12) << "vega"
                  << std::setw(12) << "theta" << std::setw(12) << "rho" << '\n';

        print("Call", op::OptionType::Call, p);
        print("Put", op::OptionType::Put, p);

        std::cout << "\nMonte Carlo (1,000,000 paths, antithetic, seed 42)\n"
                  << std::setw(5) << "" << std::setw(12) << "BS" << std::setw(12) << "MC"
                  << std::setw(12) << "std err" << "   95% CI\n";

        print_mc("Call", op::OptionType::Call, p);
        print_mc("Put", op::OptionType::Put, p);
    
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << '\n';
        return EXIT_FAILURE;
    }
    
    return EXIT_SUCCESS;
}
