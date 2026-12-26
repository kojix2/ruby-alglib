#pragma once

#include "interpolation.h"
#include <stdexcept>

namespace ruby_alglib
{
struct Spline2D
{
    alglib::spline2dinterpolant native;
    bool initialized = false;

    const alglib::spline2dinterpolant &value() const
    {
        if (!initialized)
        {
            throw std::runtime_error("the spline has not been built");
        }
        return native;
    }
};
}
