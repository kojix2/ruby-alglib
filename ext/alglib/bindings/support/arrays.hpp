#pragma once

#include <rice/rice.hpp>
#include <rice/stl.hpp>
#include "ap.h"

namespace ruby_alglib
{
using Rice::Array;

alglib::real_1d_array real_vector(const Array &values);
alglib::real_1d_array real_vector(const Array &values, alglib::ae_int_t length);
alglib::real_1d_array real_vector_slice(const Array &values, alglib::ae_int_t offset, alglib::ae_int_t length);
alglib::integer_1d_array integer_vector(const Array &values, alglib::ae_int_t length);
alglib::complex_1d_array complex_vector(const Array &values, alglib::ae_int_t length);
alglib::real_2d_array real_matrix(const Array &values);
alglib::real_2d_array real_matrix(const Array &values, alglib::ae_int_t rows, alglib::ae_int_t columns);
alglib::complex_2d_array complex_matrix(const Array &values);
alglib::complex_2d_array complex_matrix(const Array &values, alglib::ae_int_t rows, alglib::ae_int_t columns);

Array to_ruby(const alglib::real_1d_array &values);
Array to_ruby(const alglib::real_1d_array &values, alglib::ae_int_t length);
Array to_ruby(const alglib::integer_1d_array &values);
Array to_ruby(const alglib::complex_1d_array &values);
Array to_ruby(const alglib::complex_1d_array &values, alglib::ae_int_t length);
Array to_ruby(const alglib::real_2d_array &values);
Array to_ruby(const alglib::complex_2d_array &values);
}
