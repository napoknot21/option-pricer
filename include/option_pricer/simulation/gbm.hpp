#pragma once

/**
 * @file gbm.hpp
 * @brief Geometric Brownian Motion path simulation.
 *
 * Model: dS = μ S dt + σ S dW
 *
 * Simulated with the exact log-normal scheme (no discretisation error):
 * S(t + dt) = S(t) exp((μ - σ²/2) dt + σ √dt Z),  Z ~ N(0, 1)
 */

#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace op {

    /**
     * @brief Inputs of a GBM simulation.
     *
     * For risk-neutral pricing use drift = r - q.
     * For real-world scenarios (e.g. hedging backtests) use the expected return μ.
     */
    struct GBMParams
    {
        double spot;         ///< S0 : initial price (> 0)
        double drift;        ///< μ  : annualised drift
        double vol;          ///< σ  : annualised volatility (>= 0)
        double maturity;     ///< T  : horizon in years (> 0)
        std::size_t n_steps; ///< number of time steps (> 0), dt = T / n_steps
    };

    /**
     * @brief One exact GBM step.
     *
     * S(t + dt) = S(t) exp((μ - σ²/2) dt + σ √dt z)
     *
     * @param spot  Current price S(t).
     * @param drift Drift μ.
     * @param vol   Volatility σ.
     * @param dt    Time step in years.
     * @param z     Standard normal draw.
     * @return      Price S(t + dt).
     */
    double gbm_step(double spot, double drift, double vol, double dt, double z);

    /**
     * @brief Reproducible GBM path generator.
     *
     * Two simulators built with the same params and seed produce the same paths.
     */
    class GBMSimulator
    {
    public:
        /**
         * @brief Builds a simulator.
         *
         * @param params Simulation inputs.
         * @param seed   Random seed.
         * @throws std::invalid_argument if S0 <= 0, σ < 0, T <= 0 or n_steps == 0.
         */
        GBMSimulator(const GBMParams& params, std::uint64_t seed);

        /**
         * @brief Simulates one path.
         *
         * @return n_steps + 1 prices: index i is the price at time t_i = i * dt,
         *         index 0 is S0 and the last index is S(T).
         */
        std::vector<double> simulate_path();

        /// @return The simulation inputs.
        const GBMParams& params() const;

        /// @return The time step dt = T / n_steps.
        double dt() const;

    private:
        GBMParams params_;
        double dt_;
        std::mt19937_64 rng_;
        std::normal_distribution<double> normal_;
    };

} // namespace op
