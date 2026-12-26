#pragma once

#include "support/arrays.hpp"
#include <cmath>
#include <utility>

namespace ruby_alglib
{
constexpr alglib::ae_int_t nonfinite_termination = -8;

inline bool finite_number(double value) { return std::isfinite(value); }

inline bool finite_number(const alglib::complex &value)
{
    return std::isfinite(value.x) && std::isfinite(value.y);
}

template <typename Vector>
bool finite_vector(const Vector &values)
{
    for (alglib::ae_int_t i = 0; i < values.length(); ++i)
    {
        if (!finite_number(values[i])) return false;
    }
    return true;
}

template <typename Matrix>
bool finite_matrix(const Matrix &values)
{
    for (alglib::ae_int_t i = 0; i < values.rows(); ++i)
    {
        for (alglib::ae_int_t j = 0; j < values.cols(); ++j)
        {
            if (!finite_number(values[i][j])) return false;
        }
    }
    return true;
}

template <typename Report, typename Output>
Array numerical_result(Report &report, bool finite, Output output)
{
    if (report.terminationtype > 0 && !finite)
    {
        report.terminationtype = nonfinite_termination;
    }
    Array result;
    result.push(report.terminationtype == nonfinite_termination ? Rice::Object(Qnil) : Rice::Object(output()));
    result.push(std::move(report), true);
    return result;
}
}
