#pragma once

#include "support/arrays.hpp"
#include "solvers.h"
#include <utility>

namespace ruby_alglib
{
inline Array sparse_solution(const alglib::real_1d_array &values, alglib::sparsesolverreport &&report)
{
    Array result;
    result.push(to_ruby(values));
    result.push(std::move(report), true);
    return result;
}
}
