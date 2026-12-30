#pragma once

#include "support/arrays.hpp"

namespace ruby_alglib
{
// Read-only inputs. Never pass a Ruby-owned pointer into ALGLIB.
alglib::real_1d_array input_vector(Rice::Object values, std::optional<alglib::ae_int_t> length);
alglib::real_2d_array input_matrix(Rice::Object values);
}
