#include "option_pricer/simulation/gbm.hpp"

#include <cmath>
#include <stdexcept>

namespace op {

double gbm_step(double spot, double drift, double vol, double dt, double z)
{
    return spot * std::exp((drift - 0.5 * vol * vol) * dt + vol * std::sqrt(dt) * z);
}

GBMSimulator::GBMSimulator(const GBMParams& params, std::uint64_t seed)
    : params_(params), dt_(0.0), rng_(seed), normal_(0.0, 1.0)
{
    if (!(params.spot > 0.0))     throw std::invalid_argument("spot must be > 0");
    if (!(params.vol >= 0.0))     throw std::invalid_argument("vol must be >= 0");
    if (!(params.maturity > 0.0)) throw std::invalid_argument("maturity must be > 0");
    if (params.n_steps == 0)      throw std::invalid_argument("n_steps must be > 0");

    dt_ = params.maturity / static_cast<double>(params.n_steps);
}

std::vector<double> GBMSimulator::simulate_path()
{
    std::vector<double> path(params_.n_steps + 1);
    path[0] = params_.spot;

    for (std::size_t i = 1; i <= params_.n_steps; ++i)
    {
        path[i] = gbm_step(path[i - 1], params_.drift, params_.vol, dt_, normal_(rng_));
    }

    return path;
}

const GBMParams& GBMSimulator::params() const
{
    return params_;
}

double GBMSimulator::dt() const
{
    return dt_;
}

} // namespace op
