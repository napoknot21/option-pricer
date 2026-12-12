#include "option_pricer/pricing/black_scholes.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace op {

namespace {

/**
 * @brief Checks that the inputs are usable by the formulas.
 *
 * Uses !(x > 0) rather than x <= 0 so that NaN values are rejected too.
 *
 * @param p Inputs to check.
 * @throws std::invalid_argument if S <= 0, K <= 0, σ <= 0 or T < 0.
 */
void validate(const BSParams& p)
{
    if (!(p.spot > 0.0))     throw std::invalid_argument("spot must be > 0");
    if (!(p.strike > 0.0))   throw std::invalid_argument("strike must be > 0");
    if (!(p.vol > 0.0))      throw std::invalid_argument("vol must be > 0");
    if (!(p.maturity >= 0.0)) throw std::invalid_argument("maturity must be >= 0");
}

/**
 * @brief The two Black-Scholes intermediate terms.
 */
struct D12
{
    double d1;
    double d2;
};

/**
 * @brief Computes d1 and d2, shared by the price and the Greeks.
 *
 * d1 = [ln(S/K) + (r - q + σ²/2) T] / (σ √T)
 * d2 = d1 - σ √T
 *
 * @param p Validated inputs, with T > 0.
 * @return  {d1, d2}.
 */
D12 compute_d12(const BSParams& p)
{
    const double sig_sqrt_t = p.vol * std::sqrt(p.maturity);
    const double d1 = (std::log(p.spot / p.strike)
                       + (p.rate - p.dividend + 0.5 * p.vol * p.vol) * p.maturity)
                      / sig_sqrt_t;

    return {d1, d1 - sig_sqrt_t};
}

} // namespace

double norm_pdf(double x)
{
    return std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::numbers::pi);
}

double norm_cdf(double x)
{
    // erfc is accurate in both tails, unlike 1 + erf.
    return 0.5 * std::erfc(-x / std::numbers::sqrt2);
}

double bs_price(OptionType type, const BSParams& p)
{
    validate(p);

    if (p.maturity == 0.0)
    {
        return type == OptionType::Call ? std::max(p.spot - p.strike, 0.0)
                                        : std::max(p.strike - p.spot, 0.0);
    }

    const auto [d1, d2] = compute_d12(p);
    const double df_r = std::exp(-p.rate * p.maturity);
    const double df_q = std::exp(-p.dividend * p.maturity);

    if (type == OptionType::Call)
    {
        return p.spot * df_q * norm_cdf(d1) - p.strike * df_r * norm_cdf(d2);
    }
    
    return p.strike * df_r * norm_cdf(-d2) - p.spot * df_q * norm_cdf(-d1);
}

Greeks bs_greeks(OptionType type, const BSParams& p)
{
    validate(p);

    if (p.maturity == 0.0)
    {
        double delta = 0.0;
    
        if (type == OptionType::Call) delta = p.spot > p.strike ? 1.0 : 0.0;
        else                          delta = p.spot < p.strike ? -1.0 : 0.0;
    
        return {delta, 0.0, 0.0, 0.0, 0.0};
    }

    const auto [d1, d2] = compute_d12(p);
    const double sqrt_t = std::sqrt(p.maturity);
    const double df_r = std::exp(-p.rate * p.maturity);
    const double df_q = std::exp(-p.dividend * p.maturity);
    const double pdf_d1 = norm_pdf(d1);

    Greeks g{};
    // Gamma and vega are identical for calls and puts.
    g.gamma = df_q * pdf_d1 / (p.spot * p.vol * sqrt_t);
    g.vega  = p.spot * df_q * pdf_d1 * sqrt_t;

    const double theta_common = -p.spot * df_q * pdf_d1 * p.vol / (2.0 * sqrt_t);

    if (type == OptionType::Call)
    {
        g.delta = df_q * norm_cdf(d1);
    
        g.theta = theta_common
                  - p.rate * p.strike * df_r * norm_cdf(d2)
                  + p.dividend * p.spot * df_q * norm_cdf(d1);
        g.rho   = p.strike * p.maturity * df_r * norm_cdf(d2);
    } 
    else
    {
        g.delta = df_q * (norm_cdf(d1) - 1.0);
    
        g.theta = theta_common
                  + p.rate * p.strike * df_r * norm_cdf(-d2)
                  - p.dividend * p.spot * df_q * norm_cdf(-d1);
        g.rho   = -p.strike * p.maturity * df_r * norm_cdf(-d2);
    }
    
    return g;
}

} // namespace op
