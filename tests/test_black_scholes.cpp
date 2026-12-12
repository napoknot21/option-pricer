// Minimal self-contained tests for the Black-Scholes pricer (no external framework).
#include "option_pricer/pricing/black_scholes.hpp"

#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <stdexcept>

using op::BSParams;
using op::OptionType;

namespace
{

int g_failures = 0;
int g_checks = 0;

void check_close(const char* what, double got, double expected, double tol, int line)
{
    ++g_checks;
    if (std::abs(got - expected) > tol)
    {
        ++g_failures;
        std::cerr << "FAIL (line " << line << ") " << what << ": got " << got
                  << ", expected " << expected << " (tol " << tol << ")\n";
    }
}

#define CHECK_CLOSE(got, expected, tol) check_close(#got, (got), (expected), (tol), __LINE__)

void check_throws(const char* what, const std::function<void()>& f, int line)
{
    ++g_checks;
    try
    {
        f();
    }
    catch (const std::invalid_argument&)
    {
        return;
    }
    ++g_failures;
    std::cerr << "FAIL (line " << line << ") " << what << ": expected std::invalid_argument\n";
}

#define CHECK_THROWS(expr) check_throws(#expr, [&] { (void)(expr); }, __LINE__)

// ---------------------------------------------------------------------------

void test_norm_cdf()
{
    CHECK_CLOSE(op::norm_cdf(0.0), 0.5, 1e-15);
    CHECK_CLOSE(op::norm_cdf(1.96), 0.9750021048517795, 1e-12);
    CHECK_CLOSE(op::norm_cdf(-1.96), 0.0249978951482205, 1e-12);
    CHECK_CLOSE(op::norm_pdf(0.0), 0.3989422804014327, 1e-15);
}

void test_reference_prices()
{
    // Classic textbook case: S=100 K=100 r=5% sigma=20% T=1.
    const BSParams p{100.0, 100.0, 0.05, 0.20, 1.0};
    CHECK_CLOSE(op::bs_price(OptionType::Call, p), 10.450583572185565, 1e-9);
    CHECK_CLOSE(op::bs_price(OptionType::Put, p), 5.573526022256971, 1e-9);

    // Hull, "Options, Futures and Other Derivatives", example 15.6.
    const BSParams h{42.0, 40.0, 0.10, 0.20, 0.5};
    CHECK_CLOSE(op::bs_price(OptionType::Call, h), 4.76, 5e-3);
    CHECK_CLOSE(op::bs_price(OptionType::Put, h), 0.81, 5e-3);
}

void test_put_call_parity()
{
    // C - P = S e^{-qT} - K e^{-rT}
    const BSParams cases[] = {
        {100.0, 100.0, 0.05, 0.20, 1.0, 0.00},
        {80.0, 100.0, 0.01, 0.35, 0.25, 0.02},
        {150.0, 100.0, 0.03, 0.10, 3.0, 0.04},
        {100.0, 120.0, -0.005, 0.50, 2.0, 0.00},
    };
    for (const auto& p : cases)
    {
        const double lhs = op::bs_price(OptionType::Call, p) - op::bs_price(OptionType::Put, p);
        const double rhs = p.spot * std::exp(-p.dividend * p.maturity)
                         - p.strike * std::exp(-p.rate * p.maturity);
        CHECK_CLOSE(lhs, rhs, 1e-10);
    }
}

// Compare closed-form Greeks against central finite differences.
void test_greeks_vs_finite_differences()
{
    const BSParams base{100.0, 95.0, 0.03, 0.25, 0.75, 0.01};
    const double hs = 1e-3, hv = 1e-5, hr = 1e-5, ht = 1e-5;

    for (OptionType type : {OptionType::Call, OptionType::Put})
    {
        const auto g = op::bs_greeks(type, base);
        auto price = [&](BSParams p) { return op::bs_price(type, p); };

        BSParams up = base, dn = base;
        up.spot += hs; dn.spot -= hs;
        const double fd_delta = (price(up) - price(dn)) / (2 * hs);
        const double fd_gamma = (price(up) - 2 * price(base) + price(dn)) / (hs * hs);

        up = dn = base; up.vol += hv; dn.vol -= hv;
        const double fd_vega = (price(up) - price(dn)) / (2 * hv);

        up = dn = base; up.rate += hr; dn.rate -= hr;
        const double fd_rho = (price(up) - price(dn)) / (2 * hr);

        // Theta = dV/dt = -dV/dT
        up = dn = base; up.maturity += ht; dn.maturity -= ht;
        const double fd_theta = -(price(up) - price(dn)) / (2 * ht);

        CHECK_CLOSE(g.delta, fd_delta, 1e-6);
        CHECK_CLOSE(g.gamma, fd_gamma, 1e-4);
        CHECK_CLOSE(g.vega, fd_vega, 1e-5);
        CHECK_CLOSE(g.rho, fd_rho, 1e-5);
        CHECK_CLOSE(g.theta, fd_theta, 1e-5);
    }
}

void test_expiry()
{
    const BSParams itm{110.0, 100.0, 0.05, 0.2, 0.0};
    CHECK_CLOSE(op::bs_price(OptionType::Call, itm), 10.0, 0.0);
    CHECK_CLOSE(op::bs_price(OptionType::Put, itm), 0.0, 0.0);
    CHECK_CLOSE(op::bs_greeks(OptionType::Call, itm).delta, 1.0, 0.0);
    CHECK_CLOSE(op::bs_greeks(OptionType::Put, itm).delta, 0.0, 0.0);
}

void test_bounds()
{
    // Deep ITM call → delta ≈ 1, deep OTM call → price ≈ 0.
    const BSParams deep_itm{300.0, 100.0, 0.05, 0.2, 1.0};
    CHECK_CLOSE(op::bs_greeks(OptionType::Call, deep_itm).delta, 1.0, 1e-6);
    const BSParams deep_otm{30.0, 100.0, 0.05, 0.2, 1.0};
    CHECK_CLOSE(op::bs_price(OptionType::Call, deep_otm), 0.0, 1e-6);
}

void test_invalid_inputs()
{
    CHECK_THROWS(op::bs_price(OptionType::Call, BSParams{0.0, 100.0, 0.05, 0.2, 1.0}));
    CHECK_THROWS(op::bs_price(OptionType::Call, BSParams{100.0, -1.0, 0.05, 0.2, 1.0}));
    CHECK_THROWS(op::bs_price(OptionType::Call, BSParams{100.0, 100.0, 0.05, 0.0, 1.0}));
    CHECK_THROWS(op::bs_price(OptionType::Call, BSParams{100.0, 100.0, 0.05, 0.2, -1.0}));
    CHECK_THROWS(op::bs_greeks(OptionType::Put, BSParams{100.0, 100.0, 0.05, NAN, 1.0}));
}

} // namespace

int main()
{
    test_norm_cdf();
    test_reference_prices();
    test_put_call_parity();
    test_greeks_vs_finite_differences();
    test_expiry();
    test_bounds();
    test_invalid_inputs();

    std::cout << (g_checks - g_failures) << "/" << g_checks << " checks passed\n";
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
