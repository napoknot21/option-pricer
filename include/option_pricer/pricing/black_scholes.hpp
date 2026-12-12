#pragma once

namespace op {

enum class OptionType { Call, Put };

// Market and contract inputs for a European option.
// All rates are continuously compounded, annualised; maturity is in years.
struct BSParams {
    double spot;           // S  : current underlying price (> 0)
    double strike;         // K  : strike (> 0)
    double rate;           // r  : risk-free rate
    double vol;            // σ  : volatility (> 0)
    double maturity;       // T  : time to expiry in years (>= 0)
    double dividend = 0.0; // q  : continuous dividend yield
};

// Sensitivities of the option price.
//   delta = dV/dS
//   gamma = d²V/dS²
//   vega  = dV/dσ   (per 1.00 of vol, divide by 100 for "per vol point")
//   theta = dV/dt   (per year, calendar time passing; divide by 365 for per day)
//   rho   = dV/dr   (per 1.00 of rate)
struct Greeks {
    double delta;
    double gamma;
    double vega;
    double theta;
    double rho;
};

// Standard normal density and cumulative distribution.
double norm_pdf(double x);
double norm_cdf(double x);

// Black-Scholes-Merton closed-form price of a European option.
// At maturity == 0 the intrinsic value is returned.
// Throws std::invalid_argument on invalid inputs.
double bs_price(OptionType type, const BSParams& p);

// Closed-form Greeks. At maturity == 0, delta is the payoff slope
// and the other Greeks are 0.
Greeks bs_greeks(OptionType type, const BSParams& p);

} // namespace op
