#pragma once

#include "support/numerical_results.hpp"
#include "solvers.h"
#include <utility>

namespace ruby_alglib
{
template <typename Report>
Array sparse_solution(const alglib::real_1d_array &values, Report &&report)
{
    return numerical_result(report, finite_vector(values), [&] { return to_ruby(values); });
}
}
