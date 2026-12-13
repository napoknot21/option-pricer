#include "option_pricer/pricing/monte_carlo.hpp"
#include "option_pricer/simulation/gbm.hpp"

#include <cmath>
#include <random>
#include <stdexcept>

namespace op {

MCResult mc_price(OptionType type, const BSParams& p, std::size_t n_paths,
                  std::uint64_t seed, bool antithetic)
{
    validate_params(p);

    if (n_paths < 2) throw std::invalid_argument("n_paths must be >= 2");

    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);

    const double drift = p.rate - p.dividend;
    const double discount = std::exp(-p.rate * p.maturity);
    const std::size_t n_samples = antithetic ? n_paths / 2 : n_paths;

    // Welford's algorithm: numerically stable running mean and variance.
    double mean = 0.0;
    double m2 = 0.0;

    for (std::size_t i = 0; i < n_samples; ++i)
    {
        const double z = normal(rng);
        const double s_t = gbm_step(p.spot, drift, p.vol, p.maturity, z);
        double sample = payoff(type, s_t, p.strike);

        if (antithetic)
        {
            const double s_t_anti = gbm_step(p.spot, drift, p.vol, p.maturity, -z);
            sample = 0.5 * (sample + payoff(type, s_t_anti, p.strike));
        }

        const double delta = sample - mean;
        mean += delta / static_cast<double>(i + 1);
        m2 += delta * (sample - mean);
    }

    const double variance = m2 / static_cast<double>(n_samples - 1);
    const double price = discount * mean;
    const double std_error = discount * std::sqrt(variance / static_cast<double>(n_samples));

    MCResult result{};
    result.price = price;
    result.std_error = std_error;
    result.ci_low = price - 1.96 * std_error;
    result.ci_high = price + 1.96 * std_error;
    result.n_paths = antithetic ? 2 * n_samples : n_samples;

    return result;
}

} // namespace op
