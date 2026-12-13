#pragma once

/**
 * @file black_scholes.hpp
 * @brief Black-Scholes-Merton pricing and Greeks for European options.
 */

#include "option_pricer/pricing/option.hpp"

namespace op {

    /**
     * @brief Market and contract inputs for a European option.
     *
     * All rates are continuously compounded and annualised; maturity is in years.
     */
    struct BSParams
    {
        double spot;           ///< S : current underlying price (> 0)
        double strike;         ///< K : strike price (> 0)
        double rate;           ///< r : risk-free rate (e.g. 0.05 for 5%)
        double vol;            ///< σ : annualised volatility (> 0, e.g. 0.20 for 20%)
        double maturity;       ///< T : time to expiry in years (>= 0)
        double dividend = 0.0; ///< q : continuous dividend yield
    };

    /**
     * @brief Sensitivities of the option price V.
     */
    struct Greeks
    {
        double delta; ///< dV/dS   : hedge ratio, number of shares to hold
        double gamma; ///< d²V/dS² : rate of change of delta
        double vega;  ///< dV/dσ   : per 1.00 of vol (divide by 100 for one vol point)
        double theta; ///< dV/dt   : per year of time passing (divide by 365 for one day)
        double rho;   ///< dV/dr   : per 1.00 of rate (divide by 100 for one rate point)
    };

    /**
     * @brief Checks that the inputs are usable by the pricing formulas.
     *
     * Uses !(x > 0) rather than x <= 0 so that NaN values are rejected too.
     *
     * @param p Inputs to check.
     * @throws std::invalid_argument if S <= 0, K <= 0, σ <= 0 or T < 0.
     */
    void validate_params(const BSParams& p);

    /**
     * @brief Standard normal probability density function.
     *
     * n(x) = exp(-x² / 2) / sqrt(2π)
     *
     * @param x Point of evaluation.
     * @return  n(x).
     */
    double norm_pdf(double x);

    /**
     * @brief Standard normal cumulative distribution function.
     *
     * N(x) = P(Z <= x), Z ~ N(0, 1), computed as 0.5 * erfc(-x / sqrt(2)).
     *
     * @param x Point of evaluation.
     * @return  N(x), in [0, 1].
     */
    double norm_cdf(double x);

    /**
     * @brief Closed-form Black-Scholes-Merton price of a European option.
     *
     * d1 = [ln(S/K) + (r - q + σ²/2) T] / (σ √T)
     * d2 = d1 - σ √T
     *
     * Call = S e^(-qT) N(d1) - K e^(-rT) N(d2)
     * Put  = K e^(-rT) N(-d2) - S e^(-qT) N(-d1)
     *
     * When T == 0, the intrinsic value (payoff) is returned.
     *
     * @param type Call or Put.
     * @param p    Market and contract inputs.
     * @return     Option price.
     * @throws std::invalid_argument if S <= 0, K <= 0, σ <= 0, T < 0 (or NaN).
     */
    double bs_price(OptionType type, const BSParams& p);

    /**
     * @brief Closed-form Black-Scholes-Merton Greeks of a European option.
     *
     * With n = norm_pdf, N = norm_cdf and d1, d2 as in bs_price:
     *
     * Delta : call  e^(-qT) N(d1)
     *         put   e^(-qT) (N(d1) - 1)
     * Gamma :       e^(-qT) n(d1) / (S σ √T)                       (same for call/put)
     * Vega  :       S e^(-qT) n(d1) √T                             (same for call/put)
     * Theta : call  -S e^(-qT) n(d1) σ / (2√T) - r K e^(-rT) N(d2) + q S e^(-qT) N(d1)
     *         put   -S e^(-qT) n(d1) σ / (2√T) + r K e^(-rT) N(-d2) - q S e^(-qT) N(-d1)
     * Rho   : call  K T e^(-rT) N(d2)
     *         put   -K T e^(-rT) N(-d2)
     *
     * When T == 0, delta is the payoff slope (1/0 for a call, -1/0 for a put)
     * and the other Greeks are 0.
     *
     * @param type Call or Put.
     * @param p    Market and contract inputs.
     * @return     Delta, gamma, vega, theta and rho.
     * @throws std::invalid_argument on invalid inputs (see bs_price).
     */
    Greeks bs_greeks(OptionType type, const BSParams& p);

} // namespace op
