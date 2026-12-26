#include "bindings.hpp"
#include "linear_algebra/dense_inputs.hpp"
#include "linalg.h"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace dense_inputs;
using alglib::boolean_1d_array;
using alglib::real_1d_array;

struct CholeskyUpdateBuffer
{
    real_1d_array storage;
};

template <typename Update>
Array update_inverse(Array input, Length size, Update update)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_system<RealMatrix>(input, size);
    const auto n = matrix.rows();
    update(matrix, n);
    for (ae_int_t i = 0; i < n; ++i)
    {
        for (ae_int_t j = 0; j < n; ++j)
        {
            if (!std::isfinite(matrix[i][j]))
            {
                throw std::invalid_argument("the rank-one update did not produce a finite inverse");
            }
        }
    }
    replace_region(input, matrix, n, n);
    return input;
}

Array update_element(Array input, ae_int_t row, ae_int_t column, double increment, Length n)
{
    return update_inverse(input, n, [&](RealMatrix &matrix, ae_int_t order) {
        alglib::rmatrixinvupdatesimple(matrix, order, row, column, increment);
    });
}

template <auto function>
Array update_axis(Array input, ae_int_t index, Array increments, Length n)
{
    return update_inverse(input, n, [&](RealMatrix &matrix, ae_int_t order) {
        function(matrix, order, index, real_vector(increments, order), alglib::xdefault);
    });
}

Array update_outer_product(Array input, Array u, Array v, Length n)
{
    return update_inverse(input, n, [&](RealMatrix &matrix, ae_int_t order) {
        const auto left = real_vector(u, order);
        const auto right = real_vector(v, order);
        alglib::rmatrixinvupdateuv(matrix, order, left, right);
    });
}

boolean_1d_array boolean_vector(const Array &values, ae_int_t size)
{
    if (size > values.size())
    {
        throw std::invalid_argument("fix array is shorter than the matrix order");
    }
    boolean_1d_array result;
    result.setlength(size);
    for (ae_int_t i = 0; i < size; ++i)
    {
        const auto entry = values[i].value();
        if (entry != Qtrue && entry != Qfalse)
        {
            throw std::invalid_argument("fix array entries must be true or false");
        }
        result[i] = entry == Qtrue;
    }
    return result;
}

template <typename Update>
Array update_cholesky(Array input, bool upper, Length size, Update update)
{
    Rice::detail::protect(rb_check_frozen, input.value());
    auto matrix = read_system<RealMatrix>(input, size);
    const auto n = matrix.rows();
    update(matrix, n);
    replace_region(input, matrix, n, n, triangle(upper));
    return input;
}

Array cholesky_add(Array input, bool upper, Array u, Length n)
{
    return update_cholesky(input, upper, n, [&](RealMatrix &matrix, ae_int_t order) {
        alglib::spdmatrixcholeskyupdateadd1(matrix, order, upper, real_vector(u, order));
    });
}

Array cholesky_add_buffered(Array input, bool upper, Array u, CholeskyUpdateBuffer &buffer, Length n)
{
    return update_cholesky(input, upper, n, [&](RealMatrix &matrix, ae_int_t order) {
        alglib::spdmatrixcholeskyupdateadd1buf(matrix, order, upper, real_vector(u, order), buffer.storage);
    });
}

Array cholesky_fix(Array input, bool upper, Array fix, Length n)
{
    return update_cholesky(input, upper, n, [&](RealMatrix &matrix, ae_int_t order) {
        alglib::spdmatrixcholeskyupdatefix(matrix, order, upper, boolean_vector(fix, order));
    });
}

Array cholesky_fix_buffered(Array input, bool upper, Array fix, CholeskyUpdateBuffer &buffer, Length n)
{
    return update_cholesky(input, upper, n, [&](RealMatrix &matrix, ae_int_t order) {
        alglib::spdmatrixcholeskyupdatefixbuf(matrix, order, upper, boolean_vector(fix, order), buffer.storage);
    });
}
}

void bind_matrix_updates(Module raw)
{
    define_class_under<CholeskyUpdateBuffer>(raw, "CholeskyUpdateBuffer")
        .define_constructor(Constructor<CholeskyUpdateBuffer>());
    const Arg inverse("inverse"), factor("factor"), upper("upper"), buffer("buffer");
    const Arg row("row"), column("column"), delta("increment"), increments("increments");
    const auto n = Arg("n") = Length{};
    raw.define_module_function("rmatrixinvupdatesimple", &update_element, inverse, row, column, delta, n)
       .define_module_function("rmatrixinvupdaterow", &update_axis<alglib::rmatrixinvupdaterow>, inverse, row, increments, n)
       .define_module_function("rmatrixinvupdatecolumn", &update_axis<alglib::rmatrixinvupdatecolumn>, inverse, column, increments, n)
       .define_module_function("rmatrixinvupdateuv", &update_outer_product, inverse, Arg("u"), Arg("v"), n)
       .define_module_function("spdmatrixcholeskyupdateadd1", &cholesky_add, factor, upper, Arg("u"), n)
       .define_module_function("spdmatrixcholeskyupdateadd1buf", &cholesky_add_buffered, factor, upper, Arg("u"), buffer, n)
       .define_module_function("spdmatrixcholeskyupdatefix", &cholesky_fix, factor, upper, Arg("fix"), n)
       .define_module_function("spdmatrixcholeskyupdatefixbuf", &cholesky_fix_buffered, factor, upper, Arg("fix"), buffer, n);
}
}
