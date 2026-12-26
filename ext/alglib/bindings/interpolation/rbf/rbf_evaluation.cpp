#include "bindings.hpp"
#include "interpolation/rbf/rbf_model.hpp"
#include "support/arrays.hpp"
#include <array>
#include <limits>
#include <tuple>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::rbfmodel;
using alglib::rbfcalcbuffer;
using alglib::real_1d_array;

struct CalculationBuffer
{
    rbfcalcbuffer native;
    std::shared_ptr<const rbfmodel> owner;

    void require_compatible(const RBFModel &model) const
    {
        if (owner != model.native)
        {
            throw std::invalid_argument("calculation buffer belongs to a different fitted RBF model");
        }
    }
};

CalculationBuffer create_buffer(const RBFModel &model)
{
    model.require_available();
    CalculationBuffer buffer;
    alglib::rbfcreatecalcbuffer(*model.native, buffer.native);
    buffer.owner = model.native;
    return buffer;
}

void check_scalar(const RBFModel &model, ae_int_t dimensions)
{
    model.require_available();
    const auto &state = *model.native->c_ptr();
    if (state.nx != dimensions || state.ny != 1)
    {
        throw std::invalid_argument("scalar evaluation requires matching coordinates and one output component");
    }
}

void check_hessian(const RBFModel &model)
{
    constexpr auto limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));
    const auto &state = *model.native->c_ptr();
    if (state.nx > limit / state.nx / state.ny)
    {
        throw std::range_error("RBF Hessian exceeds the native storage range");
    }
}

template <std::size_t Size>
void check_outputs(const std::array<Array, Size> &arrays)
{
    for (std::size_t i = 0; i < Size; ++i)
    {
        Rice::detail::protect(rb_check_frozen, arrays[i].value());
        for (std::size_t j = 0; j < i; ++j)
        {
            if (arrays[i].value() == arrays[j].value())
            {
                throw std::invalid_argument("value and derivative buffers must be distinct arrays");
            }
        }
    }
}

template <auto function, typename... Coordinates>
double evaluate_scalar(RBFModel &model, Coordinates... coordinates)
{
    check_scalar(model, sizeof...(Coordinates));
    return function(*model.native, coordinates..., alglib::xdefault);
}

template <auto function, typename... Coordinates>
Array differentiate_scalar(RBFModel &model, Coordinates... coordinates)
{
    check_scalar(model, sizeof...(Coordinates));
    double value = 0.0;
    std::array<double, sizeof...(Coordinates)> gradient{};
    std::apply([&](auto &... derivative) {
        function(*model.native, coordinates..., value, derivative..., alglib::xdefault);
    }, gradient);
    Array result;
    result.push(value);
    for (auto derivative : gradient)
    {
        result.push(derivative);
    }
    return result;
}

Array fast(RBFModel &model, Array point)
{
    model.require_available();
    real_1d_array values;
    alglib::rbffastcalc(*model.native, real_vector(point, model.native->c_ptr()->nx), values);
    return to_ruby(values);
}

Array calculate_into(RBFModel &model, Array point, Array output)
{
    model.require_available();
    real_1d_array values;
    alglib::rbfcalcbuf(*model.native, real_vector(point, model.native->c_ptr()->nx), values);
    return write_vector_buffer(output, values);
}

Array calculate_threadsafe(const RBFModel &model, CalculationBuffer &buffer, Array point, Array output)
{
    model.require_available();
    buffer.require_compatible(model);
    real_1d_array values;
    alglib::rbftscalcbuf(*model.native, buffer.native, real_vector(point, model.native->c_ptr()->nx), values);
    return write_vector_buffer(output, values);
}

template <typename... Arrays>
Array collect(Arrays... arrays)
{
    Array result;
    (result.push(arrays), ...);
    return result;
}

Array differentiate(RBFModel &model, Array point)
{
    model.require_available();
    real_1d_array values, gradient;
    alglib::rbfdiff(*model.native, real_vector(point, model.native->c_ptr()->nx), values, gradient);
    return collect(to_ruby(values), to_ruby(gradient));
}

Array differentiate_into(RBFModel &model, Array point, Array output, Array derivatives)
{
    model.require_available();
    check_outputs(std::array{output, derivatives});
    real_1d_array values, gradient;
    alglib::rbfdiffbuf(*model.native, real_vector(point, model.native->c_ptr()->nx), values, gradient);
    return collect(write_vector_buffer(output, values), write_vector_buffer(derivatives, gradient));
}

Array differentiate_threadsafe(const RBFModel &model, CalculationBuffer &buffer, Array point, Array output, Array derivatives)
{
    model.require_available();
    buffer.require_compatible(model);
    check_outputs(std::array{output, derivatives});
    real_1d_array values, gradient;
    alglib::rbftsdiffbuf(*model.native, buffer.native, real_vector(point, model.native->c_ptr()->nx), values, gradient);
    return collect(write_vector_buffer(output, values), write_vector_buffer(derivatives, gradient));
}

Array hessian(RBFModel &model, Array point)
{
    model.require_available();
    check_hessian(model);
    real_1d_array values, gradient, second_derivatives;
    alglib::rbfhess(*model.native, real_vector(point, model.native->c_ptr()->nx), values, gradient, second_derivatives);
    return collect(to_ruby(values), to_ruby(gradient), to_ruby(second_derivatives));
}

Array hessian_into(RBFModel &model, Array point, Array output, Array derivatives, Array second)
{
    model.require_available();
    check_hessian(model);
    check_outputs(std::array{output, derivatives, second});
    real_1d_array values, gradient, second_derivatives;
    alglib::rbfhessbuf(*model.native, real_vector(point, model.native->c_ptr()->nx), values, gradient, second_derivatives);
    return collect(write_vector_buffer(output, values), write_vector_buffer(derivatives, gradient),
                   write_vector_buffer(second, second_derivatives));
}

Array hessian_threadsafe(const RBFModel &model, CalculationBuffer &buffer, Array point, Array output, Array derivatives, Array second)
{
    model.require_available();
    buffer.require_compatible(model);
    check_hessian(model);
    check_outputs(std::array{output, derivatives, second});
    real_1d_array values, gradient, second_derivatives;
    alglib::rbftshessbuf(*model.native, buffer.native, real_vector(point, model.native->c_ptr()->nx),
                         values, gradient, second_derivatives);
    return collect(write_vector_buffer(output, values), write_vector_buffer(derivatives, gradient),
                   write_vector_buffer(second, second_derivatives));
}
}

void bind_rbf_evaluation(Module raw)
{
    define_class_under<CalculationBuffer>(raw, "RBFCalcBuffer");
    const Arg model("model"), buffer("buffer"), point("point"), output("output"), derivatives("derivatives"), second("second_derivatives");
    const Arg x("x"), y("y"), z("z");
    raw.define_module_function("rbfcreatecalcbuffer", &create_buffer, model)
       .define_module_function("rbfcalc1", &evaluate_scalar<alglib::rbfcalc1, double>, model, x)
       .define_module_function("rbfcalc2", &evaluate_scalar<alglib::rbfcalc2, double, double>, model, x, y)
       .define_module_function("rbfcalc3", &evaluate_scalar<alglib::rbfcalc3, double, double, double>, model, x, y, z)
       .define_module_function("rbfdiff1", &differentiate_scalar<alglib::rbfdiff1, double>, model, x)
       .define_module_function("rbfdiff2", &differentiate_scalar<alglib::rbfdiff2, double, double>, model, x, y)
       .define_module_function("rbfdiff3", &differentiate_scalar<alglib::rbfdiff3, double, double, double>, model, x, y, z)
       .define_module_function("rbffastcalc", &fast, model, point)
       .define_module_function("rbfcalcbuf", &calculate_into, model, point, output)
       .define_module_function("rbftscalcbuf", &calculate_threadsafe, model, buffer, point, output)
       .define_module_function("rbfdiff", &differentiate, model, point)
       .define_module_function("rbfdiffbuf", &differentiate_into, model, point, output, derivatives)
       .define_module_function("rbftsdiffbuf", &differentiate_threadsafe, model, buffer, point, output, derivatives)
       .define_module_function("rbfhess", &hessian, model, point)
       .define_module_function("rbfhessbuf", &hessian_into, model, point, output, derivatives, second)
       .define_module_function("rbftshessbuf", &hessian_threadsafe, model, buffer, point, output, derivatives, second);
}
}
