#pragma once

/**
 * @file delta_hedge.hpp
 * @brief Dynamic delta hedging of a long or short European option.
 *
 * Let n = -1 for a short option (seller) and n = +1 for a long option (buyer).
 * The hedge holds the opposite delta of the option position: shares = -n Δ.
 *
 *  t = 0       pay (long) or receive (short) the premium V0 = BS price,
 *              trade the shares, the rest goes to a cash account:
 *              cash = -n V0 - shares S0 - cost
 *  each step   cash grows at the risk-free rate:      cash *= e^(r dt)
 *              dividends are reinvested in shares:    shares *= e^(q dt)
 *              on rebalancing dates, trade to hold the new hedge,
 *              financed by the cash account:           cash -= (new - shares) S + cost
 *  t = T       receive (long) or pay (short) the option payoff
 *
 *  P&L = shares S_T + cash + n payoff(S_T)
 *  cost of a trade = transaction_cost * |shares traded| * S
 *
 * Short hedged option (short gamma): wins when realised vol < implied vol.
 * Long hedged option (long gamma):   wins when realised vol > implied vol.
 * Without costs, P&L(long) = -P&L(short) on every path.
 *
 * With continuous rebalancing and realised vol equal to the pricing vol, P&L = 0.
 * With discrete rebalancing, P&L is centred on 0 with a std decreasing like 1 / sqrt(N).
 */

#include "option_pricer/pricing/option.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace op {

    /**
     * @brief Side of the option position.
     */
    enum class Position
    {
        Long,  ///< option bought: premium paid, payoff received
        Short  ///< option sold: premium received, payoff paid
    };

    /**
     * @brief Contract and model inputs of the hedge.
     *
     * The vol here is the one used to price the option and compute Δ (implied vol).
     * The vol of the simulated paths (realised vol) can be different.
     */
    struct HedgeParams
    {
        OptionType type;                  ///< Call or Put

        double strike;                    ///< K : strike (> 0)
        double rate;                      ///< r : risk-free rate
        double vol;                       ///< σ : pricing / hedging vol (> 0)
        double maturity;                  ///< T : time to expiry in years (> 0)
        double dividend = 0.0;            ///< q : continuous dividend yield

        std::size_t rebalance_every = 1;  ///< rebalance every k path steps (>= 1)

        Position position = Position::Short; ///< side of the option position
        double transaction_cost = 0.0;       ///< proportional cost per trade (e.g. 0.001 = 10 bps)
    };

    /**
     * @brief State of the hedge portfolio at one path date.
     */
    struct HedgeStep
    {
        double time;            ///< t
        double spot;            ///< S(t)
        double shares;          ///< shares held after rebalancing
        double cash;            ///< cash account after rebalancing
        double portfolio_value; ///< hedge portfolio: shares * S + cash
        double option_value;    ///< BS value of one option at t (payoff at T), unsigned
        double pnl;             ///< running P&L: portfolio_value + n * option_value
    };

    /**
     * @brief Outcome of hedging along one path.
     */
    struct HedgeResult
    {
        double premium;                 ///< option price at t = 0 (paid if long, received if short)
        double pnl;                     ///< final P&L at T, net of transaction costs
        double transaction_costs;       ///< total transaction costs paid

        std::size_t n_rebalances;       ///< number of rebalancing trades after t = 0
        std::vector<HedgeStep> history; ///< one entry per path date, if requested
    };

    /**
     * @brief Delta-hedges an option position along a given price path.
     *
     * The path must be equally spaced over [0, T]: path[i] is S at t_i = i * T / n,
     * with n = path.size() - 1.
     *
     * Transaction costs are charged on the initial trade and on every rebalancing.
     * The final position is assumed to be settled against the payoff, at no cost.
     *
     * @param params         Contract, position, pricing inputs, rebalancing and costs.
     * @param path           Underlying prices, at least 2 points.
     * @param record_history Fill HedgeResult::history (one entry per date).
     * @return               Premium, final P&L and optional history.
     * @throws std::invalid_argument on invalid params or a path with < 2 points.
     */
    HedgeResult delta_hedge(const HedgeParams& params, const std::vector<double>& path,
                            bool record_history = false);

    /**
     * @brief Statistics of the hedge P&L over many simulated paths.
     */
    struct HedgeStats
    {
        double mean_pnl;          ///< average P&L
        double std_pnl;           ///< standard deviation of the P&L
        double min_pnl;           ///< worst P&L
        double max_pnl;           ///< best P&L
        double premium;           ///< option price at t = 0
        double mean_costs;        ///< average transaction costs per path

        std::vector<double> pnls; ///< P&L of each path
    };

    /**
     * @brief Simulates GBM paths and delta-hedges the option on each of them.
     *
     * Paths follow the real-world dynamics dS = μ S dt + σ_real S dW,
     * while the hedge uses params.vol. Setting σ_real = params.vol gives the
     * textbook Black-Scholes setting.
     *
     * @param params    Contract, pricing inputs and rebalancing frequency.
     * @param spot      S0 : initial price (> 0).
     * @param real_drift μ : real-world drift of the paths.
     * @param real_vol  σ_real : realised vol of the paths (>= 0).
     * @param n_steps   Number of time steps per path (> 0).
     * @param n_paths   Number of paths (>= 2).
     * @param seed      Random seed, same seed gives the same result.
     * @return          Mean, std, min, max and every path's P&L.
     * @throws std::invalid_argument on invalid inputs.
     */
    HedgeStats simulate_hedge(const HedgeParams& params, double spot, double real_drift,
                              double real_vol, std::size_t n_steps, std::size_t n_paths,
                              std::uint64_t seed);

} // namespace op
