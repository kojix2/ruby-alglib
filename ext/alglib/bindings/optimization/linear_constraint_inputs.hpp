#pragma once

#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "optimization/programs/mathematical_program.hpp"
#include "support/reverse_communication.hpp"

namespace ruby_alglib::linear_constraint_inputs
{
using alglib::ae_int_t;
using alglib::sparsematrix;
using Length = std::optional<ae_int_t>;

template <auto function, typename Native, typename Convert>
void configure_constraints(mathematical_program::Program<Native> &program, Convert convert)
{
    // Preserve a completed solution if conversion fails before the native setter is called.
    convert(program.variables, [&](const auto &...args) {
        program.configure([&](auto &native) { function(native, args..., alglib::xdefault); });
    });
}

template <auto function, typename Protocol, typename Convert>
void configure_constraints(ReverseCommunication<Protocol> &solver, Convert convert)
{
    solver.configure([&](auto &native) {
        convert(native.variables, [&](const auto &...args) {
            function(native.state, args..., alglib::xdefault);
        });
    });
}

template <typename State, auto function>
void set_linear_signed(State &state, Array matrix, Array kinds, Length count)
{
    configure_constraints<function>(state, [&](ae_int_t variables, auto apply) {
        const auto rows = count.value_or(matrix.size());
        apply(real_matrix(matrix, rows, variables + 1), integer_vector(kinds, rows), rows);
    });
}

template <typename State, auto function>
void set_linear_dense(State &state, Array matrix, Array lower, Array upper, Length count)
{
    configure_constraints<function>(state, [&](ae_int_t variables, auto apply) {
        const auto rows = count.value_or(matrix.size());
        apply(real_matrix(matrix, rows, variables), real_vector(lower, rows), real_vector(upper, rows), rows);
    });
}

template <typename State, auto function>
void set_linear_sparse(State &state, const sparsematrix &matrix, Array lower, Array upper, Length count)
{
    configure_constraints<function>(state, [&](ae_int_t, auto apply) {
        const auto rows = count.value_or(alglib::sparsegetnrows(matrix));
        if (rows > 0)
        {
            require_initialized_crs(matrix);
        }
        apply(matrix, real_vector(lower, rows), real_vector(upper, rows), rows);
    });
}

template <typename State, auto function>
void set_linear_mixed(State &state, const sparsematrix &sparse, Array dense, Array lower, Array upper,
                      Length sparse_count, Length dense_count)
{
    configure_constraints<function>(state, [&](ae_int_t variables, auto apply) {
        const auto sparse_rows = sparse_count.value_or(alglib::sparsegetnrows(sparse));
        const auto dense_rows = dense_count.value_or(dense.size());
        if (sparse_rows < 0 || dense_rows < 0 || sparse_rows > mathematical_program::element_limit - dense_rows)
        {
            throw std::invalid_argument("invalid number of linear constraints");
        }
        if (sparse_rows > 0)
        {
            require_initialized_crs(sparse);
        }
        const auto rows = sparse_rows + dense_rows;
        apply(sparse, sparse_rows, real_matrix(dense, dense_rows, variables), dense_rows,
              real_vector(lower, rows), real_vector(upper, rows));
    });
}

template <typename State, auto function>
void add_linear_dense(State &state, Array coefficients, double lower, double upper)
{
    configure_constraints<function>(state, [&](ae_int_t variables, auto apply) {
        apply(real_vector(coefficients, variables), lower, upper);
    });
}

template <typename State, auto function>
void add_linear_sparse(State &state, Array indices, Array coefficients, double lower, double upper, Length count)
{
    configure_constraints<function>(state, [&](ae_int_t variables, auto apply) {
        const auto n = count.value_or(indices.size());
        const auto index = integer_vector(indices, n);
        for (ae_int_t i = 0; i < n; ++i)
        {
            if (index[i] < 0 || index[i] >= variables)
            {
                throw std::invalid_argument("constraint coefficient index is outside the optimization dimension");
            }
        }
        apply(index, real_vector(coefficients, n), n, lower, upper);
    });
}
}
