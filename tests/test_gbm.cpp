// Tests for the GBM path simulator.
#include "option_pricer/simulation/gbm.hpp"

#include "test_utils.hpp"

#include <cmath>
#include <vector>

using op::GBMParams;
using op::GBMSimulator;

namespace
{

void test_path_shape()
{
    GBMSimulator sim(GBMParams{100.0, 0.05, 0.2, 1.0, 252}, 42);
    const std::vector<double> path = sim.simulate_path();

    CHECK(path.size() == 253);
    CHECK_CLOSE(path.front(), 100.0, 0.0);
    CHECK_CLOSE(sim.dt(), 1.0 / 252.0, 1e-15);

    bool all_positive = true;

    for (double s : path)
    {
        all_positive = all_positive && s > 0.0;
    }

    CHECK(all_positive);
}

void test_zero_vol_is_deterministic()
{
    // With σ = 0, S(t) = S0 e^(μt).
    const GBMParams params{100.0, 0.05, 0.0, 2.0, 8};
    GBMSimulator sim(params, 1);
    const std::vector<double> path = sim.simulate_path();

    for (std::size_t i = 0; i < path.size(); ++i)
    {
        const double t = static_cast<double>(i) * sim.dt();
        CHECK_CLOSE(path[i], 100.0 * std::exp(0.05 * t), 1e-10);
    }
}

void test_reproducibility()
{
    const GBMParams params{100.0, 0.05, 0.2, 1.0, 50};
    GBMSimulator a(params, 123);
    GBMSimulator b(params, 123);
    GBMSimulator c(params, 124);

    const std::vector<double> path_a = a.simulate_path();

    CHECK(path_a == b.simulate_path());
    CHECK(path_a != c.simulate_path());
}

void test_terminal_distribution()
{
    // ln(S_T / S0) ~ N((μ - σ²/2) T, σ² T)  and  E[S_T] = S0 e^(μT).
    const double s0 = 100.0, mu = 0.08, sigma = 0.3, t = 1.5;
    const std::size_t n_paths = 100000;
    GBMSimulator sim(GBMParams{s0, mu, sigma, t, 10}, 7);

    double sum_s = 0.0, sum_log = 0.0, sum_log2 = 0.0;

    for (std::size_t i = 0; i < n_paths; ++i)
    {
        const double s_t = sim.simulate_path().back();
        const double x = std::log(s_t / s0);
        sum_s += s_t;
        sum_log += x;
        sum_log2 += x * x;
    }

    const double n = static_cast<double>(n_paths);
    const double mean_log = sum_log / n;
    const double var_log = sum_log2 / n - mean_log * mean_log;

    // Tolerances are about 4 standard errors.
    CHECK_CLOSE(mean_log, (mu - 0.5 * sigma * sigma) * t, 4.0 * sigma * std::sqrt(t / n));
    CHECK_CLOSE(var_log, sigma * sigma * t, 4.0 * sigma * sigma * t * std::sqrt(2.0 / n));
    CHECK_CLOSE(sum_s / n, s0 * std::exp(mu * t), 0.5);
}

void test_invalid_inputs()
{
    CHECK_THROWS(GBMSimulator(GBMParams{0.0, 0.05, 0.2, 1.0, 10}, 1));
    CHECK_THROWS(GBMSimulator(GBMParams{100.0, 0.05, -0.1, 1.0, 10}, 1));
    CHECK_THROWS(GBMSimulator(GBMParams{100.0, 0.05, 0.2, 0.0, 10}, 1));
    CHECK_THROWS(GBMSimulator(GBMParams{100.0, 0.05, 0.2, 1.0, 0}, 1));
}

} // namespace

int main()
{
    test_path_shape();
    test_zero_vol_is_deterministic();
    test_reproducibility();
    test_terminal_distribution();
    test_invalid_inputs();

    return test::summary();
}
