#pragma once

#include "support/arrays.hpp"
#include <cmath>

namespace ruby_alglib::vector_evaluation
{
using Rice::Array;
using Rice::Object;
using alglib::ae_int_t;
using alglib::real_1d_array;
using alglib::real_2d_array;

inline void check_callbacks(Object evaluation, Object jacobian, Object progress)
{
    if (!evaluation.respond_to("call") || (!jacobian.is_nil() && !jacobian.respond_to("call")) ||
        (!progress.is_nil() && !progress.respond_to("call")))
    {
        throw std::invalid_argument("evaluation and optional Jacobian and progress arguments must respond to call");
    }
}

inline Array require_array(Object input, ae_int_t size, const char *message)
{
    if (!RB_TYPE_P(input.value(), RUBY_T_ARRAY) || Array(input).size() != size)
    {
        throw std::invalid_argument(message);
    }
    return Array(input);
}

inline real_1d_array finite_values(Object response, ae_int_t size)
{
    const auto values = require_array(response, size, "the evaluation must return one value per function");
    auto result = real_vector(values);
    for (ae_int_t i = 0; i < size; ++i)
    {
        if (!std::isfinite(result[i]))
        {
            throw std::invalid_argument("evaluation values must be finite");
        }
    }
    return result;
}

struct Evaluation
{
    real_1d_array values;
    real_2d_array jacobian;
};

inline Evaluation finite_jacobian(Object response, ae_int_t variables, ae_int_t functions)
{
    const auto pair = require_array(response, 2, "the evaluation must return [values, jacobian]");
    const auto values = finite_values(pair[0], functions);
    const auto rows = require_array(pair[1], functions, "the Jacobian needs one row per function");
    const auto jacobian = real_matrix(rows);
    if (jacobian.cols() != variables)
    {
        throw std::invalid_argument("the Jacobian needs one column per variable");
    }
    for (ae_int_t i = 0; i < functions; ++i)
    {
        for (ae_int_t j = 0; j < variables; ++j)
        {
            if (!std::isfinite(jacobian[i][j]))
            {
                throw std::invalid_argument("Jacobian entries must be finite");
            }
        }
    }
    return {values, jacobian};
}

inline Object values_only(Object response)
{
    if (RB_TYPE_P(response.value(), RUBY_T_ARRAY))
    {
        const Array values(response);
        if (values.size() == 2 && RB_TYPE_P(values[0].value(), RUBY_T_ARRAY))
        {
            return values[0];
        }
    }
    return response;
}
}
