#pragma once

#include "interpolation.h"
#include "support/arrays.hpp"
#include <memory>
#include <stdexcept>

namespace ruby_alglib
{
struct RBFModel
{
    std::shared_ptr<alglib::rbfmodel> native = std::make_shared<alglib::rbfmodel>();
    std::shared_ptr<alglib::rbfmodel> building;
    double last_progress = 0.0;

    void require_available() const
    {
        if (building)
        {
            throw std::runtime_error("this RBF model is already being built");
        }
    }

    alglib::real_1d_array read_point(const Array &point) const
    {
        require_available();
        auto coordinates = real_vector(point, native->c_ptr()->nx);
        require_available();
        return coordinates;
    }
};
}
