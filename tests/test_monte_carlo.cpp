// Tests for the Monte Carlo pricer, checked against the Black-Scholes closed form.
#include "option_pricer/pricing/black_scholes.hpp"
#include "option_pricer/pricing/monte_carlo.hpp"

#include "test_utils.hpp"

#include <cmath>

using op::BSParams;
using op::MCResult;
using op::OptionType;

namespace
{

void test_converges_to_black_scholes()
{
    const BSParams cases[] = {
        {100.0, 100.0, 0.05, 0.20, 1.0, 0.00},
        {80.0, 100.0, 0.01, 0.35, 0.25, 0.02},
        {150.0, 100.0, 0.03, 0.10, 3.0, 0.04},
    };

    for (const auto& p : cases)
    {
        for (OptionType type : {OptionType::Call, OptionType::Put})
        {
            for (bool antithetic : {false, true})
            {
                const MCResult mc = op::mc_price(type, p, 200000, 2026, antithetic);
                const double bs = op::bs_price(type, p);

                // The MC estimate should be within ~4 standard errors of the exact price.
                CHECK_CLOSE(mc.price, bs, 4.0 * mc.std_error + 1e-12);
            }
        }
    }
}

void test_confidence_interval()
{
    const BSParams p{100.0, 100.0, 0.05, 0.20, 1.0};
    const MCResult mc = op::mc_price(OptionType::Call, p, 100000, 11);
    const double bs = op::bs_price(OptionType::Call, p);

    CHECK(mc.ci_low < bs && bs < mc.ci_high);
    CHECK_CLOSE(mc.ci_high - mc.ci_low, 2.0 * 1.96 * mc.std_error, 1e-12);
}

void test_reproducibility()
{
    const BSParams p{100.0, 100.0, 0.05, 0.20, 1.0};

    const MCResult a = op::mc_price(OptionType::Call, p, 10000, 5);
    const MCResult b = op::mc_price(OptionType::Call, p, 10000, 5);
    const MCResult c = op::mc_price(OptionType::Call, p, 10000, 6);

    CHECK(a.price == b.price);
    CHECK(a.price != c.price);
}

void test_error_scaling()
{
    // The standard error decreases like 1 / sqrt(n): 4x more paths, half the error.
    const BSParams p{100.0, 100.0, 0.05, 0.20, 1.0};

    const double se_n = op::mc_price(OptionType::Call, p, 50000, 3, false).std_error;
    const double se_4n = op::mc_price(OptionType::Call, p, 200000, 3, false).std_error;

    CHECK_CLOSE(se_4n / se_n, 0.5, 0.05);
}

void test_antithetic_reduces_variance()
{
    const BSParams p{100.0, 100.0, 0.05, 0.20, 1.0};

    const MCResult plain = op::mc_price(OptionType::Call, p, 100000, 9, false);
    const MCResult anti = op::mc_price(OptionType::Call, p, 100000, 9, true);

    CHECK(plain.n_paths == 100000);
    CHECK(anti.n_paths == 100000);
    CHECK(anti.std_error < plain.std_error);
}

void test_expiry()
{
    // T = 0: no randomness, the price is the payoff.
    const BSParams p{110.0, 100.0, 0.05, 0.20, 0.0};
    const MCResult mc = op::mc_price(OptionType::Call, p, 1000, 1);

    CHECK_CLOSE(mc.price, 10.0, 1e-12);
    CHECK_CLOSE(mc.std_error, 0.0, 1e-12);
}

void test_invalid_inputs()
{
    const BSParams ok{100.0, 100.0, 0.05, 0.20, 1.0};

    CHECK_THROWS(op::mc_price(OptionType::Call, ok, 1, 1));
    CHECK_THROWS(op::mc_price(OptionType::Call, BSParams{100.0, 100.0, 0.05, 0.0, 1.0}, 1000, 1));
    CHECK_THROWS(op::mc_price(OptionType::Call, BSParams{-1.0, 100.0, 0.05, 0.2, 1.0}, 1000, 1));
}

} // namespace

int main()
{
    test_converges_to_black_scholes();
    test_confidence_interval();
    test_reproducibility();
    test_error_scaling();
    test_antithetic_reduces_variance();
    test_expiry();
    test_invalid_inputs();

    return test::summary();
}
