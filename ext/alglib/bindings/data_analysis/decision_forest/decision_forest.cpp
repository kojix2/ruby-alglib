#include "bindings.hpp"
#include "data_analysis/decision_forest/decision_forest.hpp"
#include <cmath>

namespace ruby_alglib
{
using namespace Rice;

bool valid_forest_labels(const alglib::real_2d_array &data, alglib::ae_int_t features, alglib::ae_int_t classes)
{
    if (classes <= 1)
    {
        return true;
    }
    for (alglib::ae_int_t row = 0; row < data.rows(); ++row)
    {
        const auto label = std::floor(data[row][features] + 0.5);
        if (!(label >= 0 && static_cast<long double>(label) < static_cast<long double>(classes)))
        {
            return false;
        }
    }
    return true;
}

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;
using Length = std::optional<ae_int_t>;
using Output = std::optional<Array>;

struct Buffer
{
    alglib::decisionforestbuffer native;
    std::shared_ptr<const alglib::decisionforest> owner;
};

Buffer create_buffer(const DecisionForest &model)
{
    Buffer buffer;
    alglib::dfcreatebuffer(*model.native, buffer.native);
    buffer.owner = model.native;
    return buffer;
}

real_1d_array read_features(const DecisionForest &model, Array input)
{
    return real_vector(input, model.native->c_ptr()->nvars);
}

Array process(const DecisionForest &model, Array features, Output output)
{
    real_1d_array values;
    alglib::dfprocess(*model.native, read_features(model, features), values);
    return output ? write_vector_buffer(*output, values) : to_ruby(values);
}

Array process_fresh(const DecisionForest &model, Array features)
{
    real_1d_array values;
    alglib::dfprocessi(*model.native, read_features(model, features), values);
    return to_ruby(values);
}

Array process_buffered(const DecisionForest &model, Buffer &buffer, Array features, Output output)
{
    if (buffer.owner != model.native)
    {
        throw std::invalid_argument("evaluation buffer belongs to a different decision forest");
    }
    real_1d_array values;
    alglib::dftsprocess(*model.native, buffer.native, read_features(model, features), values);
    return output ? write_vector_buffer(*output, values) : to_ruby(values);
}

template <auto measure>
double error(const DecisionForest &model, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    if (n == 0)
    {
        return 0.0;
    }
    const auto &state = *model.native->c_ptr();
    const auto data = real_matrix(samples, n, state.nvars + 1);
    if (!valid_forest_labels(data, state.nvars, state.nclasses))
    {
        throw std::invalid_argument("decision forest class label is outside the declared range");
    }
    return measure(*model.native, data, n, alglib::xdefault);
}

}

void bind_decision_forest(Module raw)
{
    define_class_under<DecisionForest>(raw, "DecisionForest").define_method("call", &process_fresh, Arg("features"));
    define_class_under<Buffer>(raw, "DecisionForestBuffer");

    const Arg model("model"), features("features"), samples("samples");
    raw.define_module_function("dfcreatebuffer", &create_buffer, model)
       .define_module_function("dfprocess", &process, model, features, Arg("output") = Output{})
       .define_module_function("dfprocessi", &process_fresh, model, features)
       .define_module_function("dftsprocess", &process_buffered, model, Arg("buffer"), features, Arg("output") = Output{})
       .define_module_function("dfprocess0", [](const DecisionForest &forest, Array values) {
           return alglib::dfprocess0(*forest.native, read_features(forest, values));
       }, model, features)
       .define_module_function("dfclassify", [](const DecisionForest &forest, Array values) {
           return alglib::dfclassify(*forest.native, read_features(forest, values));
       }, model, features)
       .define_module_function("dfrelclserror", &error<alglib::dfrelclserror>, model, samples, Arg("n") = Length{})
       .define_module_function("dfavgce", &error<alglib::dfavgce>, model, samples, Arg("n") = Length{})
       .define_module_function("dfrmserror", &error<alglib::dfrmserror>, model, samples, Arg("n") = Length{})
       .define_module_function("dfavgerror", &error<alglib::dfavgerror>, model, samples, Arg("n") = Length{})
       .define_module_function("dfavgrelerror", &error<alglib::dfavgrelerror>, model, samples, Arg("n") = Length{})
       .define_module_function("dfbinarycompression", [](DecisionForest &forest) {
           return alglib::dfbinarycompression(*forest.native);
       }, model)
       .define_module_function("dfserialize", &serialize_decision_forest, model)
       .define_module_function("dfunserialize", &unserialize_decision_forest, Arg("text"));
}
}
