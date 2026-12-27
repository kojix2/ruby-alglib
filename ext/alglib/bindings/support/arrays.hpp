#pragma once

#include <rice/rice.hpp>
#include <rice/stl.hpp>
#include <optional>
#include "ap.h"

namespace ruby_alglib
{
using Rice::Array;

struct MatrixBlock
{
    alglib::ae_int_t rows;
    alglib::ae_int_t columns;
    alglib::ae_int_t row;
    alglib::ae_int_t column;
};

alglib::real_1d_array real_vector(const Array &values);
alglib::real_1d_array real_vector(const Array &values, alglib::ae_int_t length);
alglib::real_1d_array real_vector_slice(const Array &values, alglib::ae_int_t offset, alglib::ae_int_t length);
alglib::integer_1d_array integer_vector(const Array &values, alglib::ae_int_t length);
alglib::boolean_1d_array boolean_vector(const Array &values, alglib::ae_int_t length);
alglib::complex_1d_array complex_vector(const Array &values, alglib::ae_int_t length);
alglib::complex_1d_array complex_vector_slice(const Array &values, alglib::ae_int_t offset, alglib::ae_int_t length);
alglib::real_2d_array real_matrix(const Array &values);
alglib::real_2d_array real_matrix(const Array &values, alglib::ae_int_t rows, alglib::ae_int_t columns);
alglib::real_2d_array real_matrix(const Array &values, std::optional<alglib::ae_int_t> rows,
                                 std::optional<alglib::ae_int_t> columns);
alglib::complex_2d_array complex_matrix(const Array &values);
alglib::complex_2d_array complex_matrix(const Array &values, alglib::ae_int_t rows, alglib::ae_int_t columns);
alglib::integer_2d_array integer_matrix(const Array &values);
alglib::boolean_2d_array boolean_matrix(const Array &values);
alglib::boolean_2d_array boolean_matrix(const Array &values, alglib::ae_int_t rows, alglib::ae_int_t columns);
alglib::real_2d_array real_matrix_block(const Array &values, MatrixBlock block);
alglib::complex_2d_array complex_matrix_block(const Array &values, MatrixBlock block);

void check_matrix_block(const Array &values, MatrixBlock block);

Array array_with_capacity(alglib::ae_int_t capacity);
Array to_ruby(const alglib::real_1d_array &values);
Array to_ruby(const alglib::real_1d_array &values, alglib::ae_int_t length);
Array to_ruby(const alglib_impl::ae_vector &values, alglib::ae_int_t length);
Array to_ruby(const alglib::integer_1d_array &values);
Array to_ruby(const alglib::boolean_1d_array &values);
Array to_ruby(const alglib::complex_1d_array &values);
Array to_ruby(const alglib::complex_1d_array &values, alglib::ae_int_t length);
Array to_ruby(const alglib::real_2d_array &values);
Array to_ruby(const alglib::complex_2d_array &values);
Array to_ruby(const alglib::integer_2d_array &values);
Array to_ruby(const alglib::boolean_2d_array &values);
Array write_vector_buffer(Array output, const alglib::real_1d_array &values);
Array write_vector_buffer(Array output, const alglib::real_1d_array &values, alglib::ae_int_t length);
}
