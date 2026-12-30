#include "support/array_input.hpp"
#include "support/numerical_results.hpp"
#include <ruby/memory_view.h>
#include <cstring>
#include <limits>

namespace ruby_alglib
{
namespace
{
using alglib::ae_int_t;
using Rice::Object;
using Rice::detail::protect;

// A view is held only during the copy, with the GVL. Exporters can run Ruby
// code during both acquisition and release, so protect both calls.
template <typename Copy>
bool with_view(Object input, Copy copy)
{
    rb_memory_view_t view{};
    const int flags = RUBY_MEMORY_VIEW_FORMAT | RUBY_MEMORY_VIEW_STRIDES;
    if (!protect(rb_memory_view_get, input.value(), &view, flags))
    {
        return false;
    }
    try
    {
        copy(view);
    }
    catch (...)
    {
        protect(rb_memory_view_release, &view);
        throw;
    }
    protect(rb_memory_view_release, &view);
    return true;
}

struct Layout
{
    ae_int_t rows, columns;
    size_t row_stride, column_stride;
    bool single;
};

// Accept native floats only. Disallow indirect, backward and out-of-span
// accesses, including integer overflow in shape/stride arithmetic.
Layout layout(const rb_memory_view_t &view)
{
    const bool single = view.format && std::strcmp(view.format, "f") == 0;
    const size_t width = single ? sizeof(float) : sizeof(double);
    if (!view.format || (!single && std::strcmp(view.format, "d") != 0) ||
        view.item_size != static_cast<ssize_t>(width) || view.sub_offsets ||
        (view.ndim != 1 && view.ndim != 2) || !view.strides || view.byte_size < 0 ||
        (!view.shape && (view.ndim != 1 || view.byte_size % view.item_size != 0)))
    {
        throw std::invalid_argument("expected a direct 1D or 2D MemoryView of native floats or doubles");
    }

    const auto rows = view.shape ? view.shape[0] : view.byte_size / view.item_size;
    const auto columns = view.ndim == 1 ? 1 : view.shape[1];
    const auto limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));
    if (rows < 0 || columns < 0 || rows > limit || columns > limit ||
        (columns && rows > limit / columns) || (rows && columns && !view.data))
    {
        throw std::invalid_argument("invalid MemoryView shape or data");
    }
    size_t remaining = static_cast<size_t>(view.byte_size);
    if (rows && columns)
    {
        if (remaining < width || static_cast<size_t>(rows * columns) > remaining / width)
        {
            throw std::invalid_argument("MemoryView shape exceeds its byte size");
        }
        remaining -= width;
        for (int axis = 0; axis < view.ndim; ++axis)
        {
            const auto stride = view.strides[axis];
            const auto steps = static_cast<size_t>((axis == 0 ? rows : columns) - 1);
            if (stride < 0 || (steps && static_cast<size_t>(stride) > remaining / steps))
            {
                throw std::invalid_argument("MemoryView strides exceed its byte size");
            }
            remaining -= steps * stride;
        }
    }
    return {rows, columns, static_cast<size_t>(view.strides[0]),
            view.ndim == 1 ? 0 : static_cast<size_t>(view.strides[1]), single};
}

void copy_row(double *out, const char *data, size_t stride, ae_int_t count, bool single)
{
    if (!single && stride == sizeof(double))
    {
        std::memcpy(out, data, count * sizeof(double));
        return;
    }
    for (ae_int_t i = 0; i < count; ++i)
    {
        // A memory view need not be aligned for C++ typed loads.
        if (single)
        {
            float value;
            std::memcpy(&value, data + i * stride, sizeof(value));
            out[i] = value;
        }
        else
        {
            std::memcpy(&out[i], data + i * stride, sizeof(double));
        }
    }
}

void copy_vector(const rb_memory_view_t &view, alglib::real_1d_array &out, std::optional<ae_int_t> n)
{
    const auto shape = layout(view);
    const auto count = n.value_or(shape.rows);
    if (view.ndim != 1 || count < 0 || count > shape.rows)
    {
        throw std::invalid_argument("expected a vector with at least the requested length");
    }
    out.setlength(count);
    if (count)
    {
        copy_row(out.getcontent(), static_cast<const char *>(view.data), shape.row_stride, count, shape.single);
    }
}

void copy_matrix(const rb_memory_view_t &view, alglib::real_2d_array &out)
{
    const auto shape = layout(view);
    if (view.ndim != 2 || !shape.rows || !shape.columns)
    {
        throw std::invalid_argument("expected a nonempty matrix");
    }
    out.setlength(shape.rows, shape.columns);
    const auto data = static_cast<const char *>(view.data);
    for (ae_int_t i = 0; i < shape.rows; ++i)
    {
        copy_row(out[i], data + i * shape.row_stride, shape.column_stride, shape.columns, shape.single);
    }
}

// General Ruby workflows need arrays for validation, indexing and mutation.
// Build the Ruby objects only after releasing the borrowed view.
Object unpack(Object input)
{
    alglib::real_1d_array vector;
    alglib::real_2d_array matrix;
    bool is_vector = false;
    if (!with_view(input, [&](const auto &view) {
        is_vector = view.ndim == 1;
        if (is_vector)
        {
            copy_vector(view, vector, std::nullopt);
        }
        else
        {
            copy_matrix(view, matrix);
        }
    }))
    {
        return Object(Qnil);
    }
    return is_vector ? to_ruby(vector) : to_ruby(matrix);
}

Object prepare(Object input)
{
    if (RB_TYPE_P(input.value(), RUBY_T_ARRAY))
    {
        return input;
    }
    const auto mod = protect(rb_const_get, rb_cObject, rb_intern("Alglib"));
    return Object(protect(rb_const_get, mod, rb_intern("ArrayInput"))).call("prepare", input);
}
}

alglib::real_1d_array input_vector(Object values, std::optional<ae_int_t> length)
{
    const auto input = prepare(values);
    if (RB_TYPE_P(input.value(), RUBY_T_ARRAY))
    {
        const Array array(input);
        return real_vector(array, length.value_or(array.size()));
    }
    alglib::real_1d_array result;
    if (!with_view(input, [&](const auto &view) { copy_vector(view, result, length); }))
    {
        throw std::invalid_argument("expected an array or a numeric MemoryView vector");
    }
    if (!finite_vector(result))
    {
        throw std::invalid_argument("MemoryView vector must contain finite numbers");
    }
    return result;
}

alglib::real_2d_array input_matrix(Object values)
{
    const auto input = prepare(values);
    if (RB_TYPE_P(input.value(), RUBY_T_ARRAY))
    {
        return real_matrix(Array(input));
    }
    alglib::real_2d_array result;
    if (!with_view(input, [&](const auto &view) { copy_matrix(view, result); }))
    {
        throw std::invalid_argument("expected an array or a numeric MemoryView matrix");
    }
    if (!finite_matrix(result))
    {
        throw std::invalid_argument("MemoryView matrix must contain finite numbers");
    }
    return result;
}

void bind_array_input(Rice::Module alglib_module)
{
    Rice::define_module_under(alglib_module, "ArrayInput")
        .define_module_function("unpack", &unpack)
        .define_module_function("available?", +[](Object value) {
            return protect(rb_memory_view_available_p, value.value());
        });
}
}
