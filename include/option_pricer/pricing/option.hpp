#pragma once

/**
 * @file option.hpp
 * @brief Option type and payoff, shared by every pricer.
 */

#include <algorithm>

namespace op {

    /**
     * @brief Option payoff type.
     */
    enum class OptionType { Call, Put };

    /**
     * @brief Payoff of a European option at expiry.
     *
     * Call: max(S - K, 0)
     * Put:  max(K - S, 0)
     *
     * @param type   Call or Put.
     * @param spot   Underlying price at expiry S.
     * @param strike Strike price K.
     * @return       Payoff, >= 0.
     */
    inline double payoff(OptionType type, double spot, double strike)
    {
        if (type == OptionType::Call)
        {
            return std::max(spot - strike, 0.0);
        }

        return std::max(strike - spot, 0.0);
    }

} // namespace op
