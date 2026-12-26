#include "bindings.hpp"
#include "optimization/quadratic_program.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace mathematical_program;
using alglib::integer_1d_array;
using alglib::minqpstate;
using SignedLinear = void (*)(minqpstate &, const real_2d_array &, const integer_1d_array &, ae_int_t, alglib::xparams);
using DenseLinear = void (*)(minqpstate &, const real_2d_array &, const real_1d_array &, const real_1d_array &, ae_int_t, alglib::xparams);

void set_sparse_signed(QuadraticProgram &program, const sparsematrix &matrix, Array types, Length rows)
{
    const auto count = rows.value_or(alglib::sparsegetnrows(matrix));
    if (count > 0)
    {
        require_initialized_crs(matrix);
    }
    configure<QuadraticProgram, alglib::minqpsetlcsparse>(program, matrix, integer_vector(types, count), count);
}

template <bool legacy>
void set_mixed_signed(QuadraticProgram &program, const sparsematrix &sparse, Array sparse_types,
                      Array dense, Array dense_types, Length sparse_count, Length dense_count)
{
    const auto sparse_rows = sparse_count.value_or(alglib::sparsegetnrows(sparse));
    const auto dense_rows = dense_count.value_or(dense.size());
    if (sparse_rows > 0)
    {
        require_initialized_crs(sparse);
    }
    const auto from_sparse = integer_vector(sparse_types, sparse_rows);
    const auto from_dense = integer_vector(dense_types, dense_rows);
    const auto values = real_matrix(dense, dense_rows, program.variables + 1);
    if constexpr (legacy)
    {
        configure<QuadraticProgram, alglib::minqpsetlcmixedlegacy>(program, values, from_dense, dense_rows,
                                                                sparse, from_sparse, sparse_rows);
    }
    else
    {
        configure<QuadraticProgram, alglib::minqpsetlcmixed>(program, sparse, from_sparse, sparse_rows,
                                                          values, from_dense, dense_rows);
    }
}

void set_mixed(QuadraticProgram &program, const sparsematrix &sparse, Array dense, Array lower, Array upper,
               Length sparse_count, Length dense_count)
{
    const auto sparse_rows = sparse_count.value_or(alglib::sparsegetnrows(sparse));
    const auto dense_rows = dense_count.value_or(dense.size());
    if (sparse_rows < 0 || dense_rows < 0 || sparse_rows > element_limit - dense_rows)
    {
        throw std::invalid_argument("invalid number of linear constraints");
    }
    if (sparse_rows > 0)
    {
        require_initialized_crs(sparse);
    }
    const auto count = sparse_rows + dense_rows;
    configure<QuadraticProgram, alglib::minqpsetlc2mixed>(program, sparse, sparse_rows,
        real_matrix(dense, dense_rows, program.variables), dense_rows, real_vector(lower, count), real_vector(upper, count));
}

ae_int_t add_quadratic_sparse(QuadraticProgram &program, const sparsematrix &matrix, bool upper, Array linear,
                             double lower, double upper_bound, bool origin)
{
    require_initialized_crs(matrix);
    return configure<QuadraticProgram, alglib::minqpaddqc2>(program, matrix, upper, real_vector(linear, program.variables),
                                                           lower, upper_bound, origin);
}

ae_int_t add_quadratic_dense(QuadraticProgram &program, Array matrix, bool upper, Array linear,
                            double lower, double upper_bound, bool origin)
{
    const auto n = program.variables;
    return configure<QuadraticProgram, alglib::minqpaddqc2dense>(program, real_matrix(matrix, n, n), upper,
                                                               real_vector(linear, n), lower, upper_bound, origin);
}

ae_int_t add_quadratic_list(QuadraticProgram &program, Array rows, Array columns, Array values, bool upper,
                           Array indices, Array linear, double lower, double upper_bound, bool origin)
{
    const auto nnz = values.size();
    const auto nlinear = linear.size();
    return configure<QuadraticProgram, alglib::minqpaddqc2list>(program, integer_vector(rows, nnz),
        integer_vector(columns, nnz), real_vector(values, nnz), nnz, upper,
        integer_vector(indices, nlinear), real_vector(linear, nlinear), nlinear, lower, upper_bound, origin);
}

ae_int_t add_second_order_cone(QuadraticProgram &program, Array indices, Array multipliers, Array offsets,
                              double theta, bool origin, Length count)
{
    const auto n = count.value_or(indices.size());
    return configure<QuadraticProgram, alglib::minqpaddsoccorthogonal>(program, integer_vector(indices, n),
        real_vector(multipliers, n), real_vector(offsets, n), n, theta, origin);
}

ae_int_t add_power_cone(QuadraticProgram &program, Array indices, Array multipliers, Array offsets, double theta,
                        Array powers, bool origin, Length count)
{
    const auto n = count.value_or(indices.size());
    return configure<QuadraticProgram, alglib::minqpaddpowccorthogonal>(program, integer_vector(indices, n),
        real_vector(multipliers, n), real_vector(offsets, n), n, theta, real_vector(powers), powers.size(), origin);
}
}

void bind_quadratic_program_constraints(Module raw)
{
    const Arg state("state"), matrix("matrix"), lower("lower"), upper("upper"), triangle("upper_triangle");
    const Arg coefficients("coefficients"), linear("linear_term"), sparse("sparse"), dense("dense");
    const Arg indices("indices"), first("first"), end("end"), axis("axis"), theta("theta");
    const auto count = Arg("count") = Length{};
    const auto n_sparse = Arg("sparse_count") = Length{};
    const auto n_dense = Arg("dense_count") = Length{};
    const auto origin = Arg("apply_origin") = false;
    raw.define_module_function("minqpsetlc", &set_linear_signed<QuadraticProgram, static_cast<SignedLinear>(alglib::minqpsetlc)>,
                               state, matrix, Arg("types"), count)
       .define_module_function("minqpsetlcsparse", &set_sparse_signed, state, matrix, Arg("types"), count)
       .define_module_function("minqpsetlcmixed", &set_mixed_signed<false>, state, sparse, Arg("sparse_types"),
                               dense, Arg("dense_types"), n_sparse, n_dense)
       .define_module_function("minqpsetlcmixedlegacy",
          [](QuadraticProgram &program, Array dense_matrix, Array dense_kinds, const sparsematrix &sparse_matrix,
             Array sparse_kinds, Length dense_count, Length sparse_count) {
               set_mixed_signed<true>(program, sparse_matrix, sparse_kinds, dense_matrix, dense_kinds, sparse_count, dense_count);
          }, state, dense, Arg("dense_types"), sparse, Arg("sparse_types"), n_dense, n_sparse)
       .define_module_function("minqpsetlc2dense", &set_linear_dense<QuadraticProgram, static_cast<DenseLinear>(alglib::minqpsetlc2dense)>,
                               state, matrix, lower, upper, count)
       .define_module_function("minqpsetlc2", &set_linear_sparse<QuadraticProgram, alglib::minqpsetlc2>,
                               state, matrix, lower, upper, count)
       .define_module_function("minqpsetlc2mixed", &set_mixed, state, sparse, dense, lower, upper, n_sparse, n_dense)
       .define_module_function("minqpaddlc2dense", &add_linear_dense<QuadraticProgram, alglib::minqpaddlc2dense>,
                               state, coefficients, lower, upper)
       .define_module_function("minqpaddlc2", &add_linear_sparse<QuadraticProgram, alglib::minqpaddlc2>,
                               state, indices, coefficients, lower, upper, count)
       .define_module_function("minqpaddlc2sparsefromdense", &add_linear_dense<QuadraticProgram, alglib::minqpaddlc2sparsefromdense>,
                               state, coefficients, lower, upper)
       .define_module_function("minqpclearqc", &configure<QuadraticProgram, alglib::minqpclearqc>, state)
       .define_module_function("minqpaddqc2", &add_quadratic_sparse, state, matrix, triangle, linear, lower, upper, origin)
       .define_module_function("minqpaddqc2dense", &add_quadratic_dense, state, matrix, triangle, linear, lower, upper, origin)
       .define_module_function("minqpaddqc2list", &add_quadratic_list, state, Arg("rows"), Arg("columns"), Arg("values"),
                               triangle, Arg("linear_indices"), Arg("linear_values"), lower, upper, origin)
       .define_module_function("minqpclearcc", &configure<QuadraticProgram, alglib::minqpclearcc>, state)
       .define_module_function("minqpaddsoccprimitive",
                               &configure<QuadraticProgram, alglib::minqpaddsoccprimitive, ae_int_t, ae_int_t, ae_int_t, bool>,
                               state, first, end, axis, origin)
       .define_module_function("minqpaddsoccorthogonal", &add_second_order_cone,
                               state, indices, Arg("multipliers"), Arg("offsets"), theta, origin, count)
       .define_module_function("minqpaddpowccprimitive",
                               &configure<QuadraticProgram, alglib::minqpaddpowccprimitive, ae_int_t, ae_int_t, ae_int_t, double, bool>,
                               state, first, end, axis, Arg("power"), origin)
       .define_module_function("minqpaddpowccorthogonal", &add_power_cone, state, indices, Arg("multipliers"), Arg("offsets"),
                               theta, Arg("powers"), origin, count);
}
}
