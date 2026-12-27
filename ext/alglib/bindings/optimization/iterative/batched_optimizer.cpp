#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "optimization/iterative/batched_optimizer.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

namespace ruby_alglib::batched_optimizer
{
using namespace Rice;

namespace
{
using namespace vector_evaluation;
using alglib::sparsematrix;
using alglib_impl::rcommv2_buffers;
using alglib_impl::rcommv2_callbacks;
using alglib_impl::rcommv2_request;

constexpr ae_int_t progress_request = -1;
constexpr ae_int_t sparse_jacobian = 1;
constexpr ae_int_t dense_jacobian = 2;
constexpr ae_int_t difference_sum = 3;
constexpr ae_int_t values_request = 4;
constexpr ae_int_t difference_pairs = 5;

template <typename Visit>
void for_pending_evaluations(const rcommstate &state, Visit visit)
{
    const auto n = state.queryvars;
    const auto width = n + state.querydim;
    const bool paired = state.requesttype == difference_pairs;
    const bool numerical = state.requesttype == difference_sum || paired;
    const auto entry_width = paired ? 3 : 2;
    const auto formula_width = numerical ? n * state.queryformulasize * entry_width : 0;
    const auto stride = width + formula_width;
    const auto *buffer = state.querydata.ptr.p_double;
    if (numerical)
    {
        for (ae_int_t i = 0; i < state.querysize; ++i)
        {
            const auto *base = buffer + i * stride;
            const auto *formula = base + width;
            for (ae_int_t variable = 0; variable < n; ++variable)
            {
                for (ae_int_t term = 0; term < state.queryformulasize; ++term, formula += entry_width)
                {
                    if (formula[entry_width - 1] == 0)
                    {
                        continue;
                    }
                    if (formula[0] != base[variable])
                    {
                        visit(base, variable, formula[0]);
                    }
                    if (paired && formula[1] != base[variable])
                    {
                        visit(base, variable, formula[1]);
                    }
                }
            }
        }
    }

    for (ae_int_t i = 0; i < state.querysize; ++i)
    {
        visit(buffer + i * stride, -1, 0.0);
    }
}

struct Replies
{
    std::vector<real_1d_array> values;
    std::vector<real_2d_array> jacobians;
    std::vector<sparsematrix> sparse_jacobians;
    std::size_t index = 0;
};

void supply_values(const real_1d_array &, real_1d_array &values, void *opaque)
{
    auto &reply = *static_cast<Replies *>(opaque);
    const auto &input = reply.values.at(reply.index++);
    std::copy_n(input.getcontent(), input.length(), &values[0]);
}

void supply_jacobian(const real_1d_array &x, real_1d_array &values, real_2d_array &matrix, void *opaque)
{
    auto &reply = *static_cast<Replies *>(opaque);
    const auto &input = reply.jacobians.at(reply.index);
    for (ae_int_t row = 0; row < input.rows(); ++row)
    {
        std::copy_n(input[row], input.cols(), matrix[row]);
    }
    supply_values(x, values, opaque);
}

void supply_sparse(const real_1d_array &x, real_1d_array &values, sparsematrix &matrix, void *opaque)
{
    auto &reply = *static_cast<Replies *>(opaque);
    matrix = reply.sparse_jacobians.at(reply.index);
    supply_values(x, values, opaque);
}

void supply_parameterized_values(const real_1d_array &x, const real_1d_array &, real_1d_array &values, void *opaque)
{
    supply_values(x, values, opaque);
}

void supply_parameterized_jacobian(const real_1d_array &x, const real_1d_array &, real_1d_array &values,
                                   real_2d_array &matrix, void *opaque)
{
    supply_jacobian(x, values, matrix, opaque);
}

void supply_parameterized_sparse(const real_1d_array &x, const real_1d_array &, real_1d_array &values,
                                 sparsematrix &matrix, void *opaque)
{
    supply_sparse(x, values, matrix, opaque);
}

void deliver(rcommstate &state, Replies &replies)
{
    rcommv2_request request(&state, &replies, "ruby-alglib");
    rcommv2_buffers buffers(&state);
    rcommv2_callbacks callbacks;
    if (state.requesttype == dense_jacobian)
    {
        callbacks.jac = state.querydim == 0 ? &supply_jacobian : nullptr;
        callbacks.jac_p = state.querydim == 0 ? nullptr : &supply_parameterized_jacobian;
    }
    else if (state.requesttype == sparse_jacobian)
    {
        callbacks.sjac = state.querydim == 0 ? &supply_sparse : nullptr;
        callbacks.sjac_p = state.querydim == 0 ? nullptr : &supply_parameterized_sparse;
    }
    else
    {
        callbacks.fvec = state.querydim == 0 ? &supply_values : nullptr;
        callbacks.fvec_p = state.querydim == 0 ? nullptr : &supply_parameterized_values;
    }
    NativeEnvironment environment;
    jmp_buf jump;
    if (setjmp(jump))
    {
        throw alglib::ap_error(environment.state.error_msg);
    }
    alglib_impl::ae_state_set_break_jump(&environment.state, &jump);
    request.process_standard(&state, callbacks, buffers, &environment.state);
}
}

Object request(const rcommstate &state)
{
    Array query;
    if (state.requesttype == progress_request)
    {
        query.push(Symbol("progress"));
        query.push(to_ruby(state.reportx, state.queryvars));
        query.push(state.reportf);
        return query;
    }

    switch (state.requesttype)
    {
    case sparse_jacobian:
        query.push(Symbol("sparse_jacobian"));
        break;
    case dense_jacobian:
        query.push(Symbol("jacobian"));
        break;
    case difference_sum:
    case values_request:
    case difference_pairs:
        query.push(Symbol("values"));
        break;
    default:
        throw std::runtime_error("unexpected optimization batch request");
    }

    Array points, parameters;
    for_pending_evaluations(state, [&](const double *point, ae_int_t varied, double replacement) {
        Array values = array_with_capacity(state.queryvars);
        for (ae_int_t i = 0; i < state.queryvars; ++i)
        {
            values.push(i == varied ? replacement : point[i]);
        }
        points.push(values);
        if (state.querydim > 0)
        {
            Array context = array_with_capacity(state.querydim);
            for (ae_int_t i = 0; i < state.querydim; ++i)
            {
                context.push(point[state.queryvars + i]);
            }
            parameters.push(context);
        }
    });
    query.push(points);
    query.push(state.querydim > 0 ? Object(parameters) : Object(Qnil));
    return query;
}

void reply(rcommstate &state, Object response)
{
    if (state.requesttype == progress_request)
    {
        if (!response.is_nil())
        {
            throw std::invalid_argument("progress notifications do not accept a reply");
        }
        state.requesttype = 0;
        return;
    }
    ae_int_t count = 0;
    for_pending_evaluations(state, [&](const double *, ae_int_t, double) { ++count; });
    const auto entries = require_array(response, count, "supply one response per requested evaluation point");
    Replies replies;
    replies.values.reserve(count);
    for (ae_int_t i = 0; i < count; ++i)
    {
        const Object entry = entries[i];
        if (state.requesttype == dense_jacobian)
        {
            const auto evaluated = finite_jacobian(entry, state.queryvars, state.queryfuncs);
            replies.values.push_back(evaluated.values);
            replies.jacobians.push_back(evaluated.jacobian);
        }
        else if (state.requesttype == sparse_jacobian)
        {
            const auto pair = require_array(entry, 2, "supply [values, sparse_jacobian] for each evaluation point");
            const auto &matrix = Rice::detail::From_Ruby<const sparsematrix &>().convert(pair[1].value());
            if (!alglib::sparseiscrs(matrix) || alglib::sparsegetnrows(matrix) != state.queryfuncs ||
                alglib::sparsegetncols(matrix) != state.queryvars)
            {
                throw std::invalid_argument("the Jacobian must be a CRS matrix with one row per function and one column per variable");
            }
            require_initialized_crs(matrix);
            ae_int_t a = 0, b = 0, row, col;
            double value;
            while (alglib::sparseenumerate(matrix, a, b, row, col, value))
            {
                if (!std::isfinite(value))
                {
                    throw std::invalid_argument("Jacobian entries must be finite");
                }
            }
            replies.values.push_back(finite_values(pair[0], state.queryfuncs));
            replies.sparse_jacobians.push_back(matrix);
        }
        else
        {
            replies.values.push_back(finite_values(entry, state.queryfuncs));
        }
    }
    deliver(state, replies);
}
}
