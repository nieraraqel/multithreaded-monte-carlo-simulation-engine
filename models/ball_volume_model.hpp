#pragma once
#include "../engine/model.hpp"
#include <cmath>
#include <random>

namespace mc::models {

// One sample is a random point in the cube [-1, 1]^n. It returns the cube
// volume 2^n if the point is inside the unit ball and 0 otherwise,
// so the mean of the samples is the ball volume.
class BallVolumeModel : public IModel {
public:
    explicit BallVolumeModel(int dim)
        : dim_(dim), cube_volume_(std::ldexp(1.0, dim)) {}

    double sample(std::mt19937& rng) const override {
        std::uniform_real_distribution<double> dist(-1.0, 1.0);
        double s = 0.0;
        for (int i = 0; i < dim_; ++i) {
            double x = dist(rng);
            s += x * x;
        }
        return s <= 1.0 ? cube_volume_ : 0.0;
    }

    double reference() const override {
        return std::exp(0.5 * dim_ * std::log(M_PI) - std::lgamma(0.5 * dim_ + 1.0));
    }

    const char* name() const override {
        return "Ball Volume";
    }

private:
    int    dim_;
    double cube_volume_;
};

}
