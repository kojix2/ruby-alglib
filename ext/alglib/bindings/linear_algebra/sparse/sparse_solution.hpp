#pragma once

#include "support/arrays.hpp"
#include "solvers.h"
#include <utility>

namespace ruby_alglib
{
template <typename Report>
Array sparse_solution(const alglib::real_1d_array &values, Report &&report)
{
    Array result;
    result.push(to_ruby(values));
    result.push(std::move(report), true);
    return result;
}
}
