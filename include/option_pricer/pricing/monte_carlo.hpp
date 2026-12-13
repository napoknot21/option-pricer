#pragma once

/**
 * @file monte_carlo.hpp
 * @brief Monte Carlo pricing of European options under risk-neutral GBM.
 */

#include "option_pricer/pricing/black_scholes.hpp"
#include "option_pricer/pricing/option.hpp"

#include <cstddef>
#include <cstdint>

namespace op {

    /**
     * @brief Result of a Monte Carlo estimation.
     */
    struct MCResult
    {
        double price;        ///< estimated option price
        double std_error;    ///< standard error of the estimate
        double ci_low;       ///< lower bound of the 95% confidence interval
        double ci_high;      ///< upper bound of the 95% confidence interval
        std::size_t n_paths; ///< number of simulated paths actually used
    };

    /**
     * @brief Monte Carlo price of a European option.
     *
     * Under the risk-neutral measure, S(T) is sampled exactly:
     * S(T) = S0 exp((r - q - σ²/2) T + σ √T Z),  Z ~ N(0, 1)
     *
     * price = e^(-rT) * mean(payoff(S(T)))
     * std_error = e^(-rT) * stddev(payoff) / sqrt(n)
     * 95% CI = price ± 1.96 * std_error
     *
     * With antithetic variates, each draw Z is paired with -Z and the
     * estimator averages the two payoffs; this reduces the variance at no extra cost.
     *
     * @param type       Call or Put.
     * @param p          Market and contract inputs.
     * @param n_paths    Number of paths (>= 2). With antithetic variates,
     *                   n_paths / 2 pairs are used (rounded down).
     * @param seed       Random seed, same seed gives the same result.
     * @param antithetic Use antithetic variates.
     * @return           Price, standard error and confidence interval.
     * @throws std::invalid_argument on invalid inputs or n_paths < 2.
     */
    MCResult mc_price(OptionType type, const BSParams& p, std::size_t n_paths,
                      std::uint64_t seed, bool antithetic = true);

} // namespace op
