#include "bindings.hpp"
#include "dataanalysis.h"
#include "support/arrays.hpp"
#include <cmath>
#include <limits>
#include <memory>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::knnbuffer;
using alglib::knnbuilder;
using alglib::knnmodel;
using alglib::knnreport;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;
using Output = std::optional<Array>;

struct Model
{
    std::shared_ptr<knnmodel> native = std::make_shared<knnmodel>();
};

struct Buffer
{
    knnbuffer native;
    std::shared_ptr<const knnmodel> owner;
};

constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

struct Dataset
{
    real_2d_array values;
    ae_int_t features;
};

Dataset read_samples(Array samples, Length n, Length variables, ae_int_t outputs)
{
    if (outputs < 1 || outputs > element_limit || (variables && (*variables < 1 || *variables > element_limit - outputs)))
    {
        throw std::invalid_argument("invalid number of KNN inputs or outputs");
    }
    const Length columns = variables ? Length{*variables + outputs} : Length{};
    const auto values = real_matrix(samples, n, columns);
    const auto features = variables.value_or(values.cols() - outputs);
    if (features < 1 || values.rows() < 1)
    {
        throw std::invalid_argument("KNN training requires input features and at least one row");
    }
    return {values, features};
}

void validate_labels(const real_2d_array &data, ae_int_t features, ae_int_t classes)
{
    for (ae_int_t row = 0; row < data.rows(); ++row)
    {
        const auto label = std::floor(data[row][features] + 0.5);
        if (!(label >= 0 && static_cast<long double>(label) < static_cast<long double>(classes)))
        {
            throw std::invalid_argument("KNN class label is outside the declared range");
        }
    }
}

knnbuilder create()
{
    knnbuilder builder;
    alglib::knnbuildercreate(builder);
    return builder;
}

void set_regression(knnbuilder &builder, Array samples, Length variables, ae_int_t outputs, Length count)
{
    const auto data = read_samples(samples, count, variables, outputs);
    alglib::knnbuildersetdatasetreg(builder, data.values, data.values.rows(), data.features, outputs);
}

void set_classification(knnbuilder &builder, Array samples, ae_int_t classes, Length variables, Length count)
{
    if (classes < 2 || classes > element_limit)
    {
        throw std::invalid_argument("KNN classification needs at least two classes");
    }
    const auto data = read_samples(samples, count, variables, 1);
    validate_labels(data.values, data.features, classes);
    alglib::knnbuildersetdatasetcls(builder, data.values, data.values.rows(), data.features, classes);
}

void set_norm(knnbuilder &builder, ae_int_t norm)
{
    alglib::knnbuildersetnorm(builder, norm);
}

Array build(knnbuilder &builder, ae_int_t k, double epsilon)
{
    Model model;
    knnreport report;
    alglib::knnbuilderbuildknnmodel(builder, k, epsilon, *model.native, report);
    if (model.native->c_ptr()->isdummy)
    {
        // The native empty-dataset branch skips initialization of the model's default buffer.
        knnbuffer internal(&model.native->c_ptr()->buffer);
        alglib::knncreatebuffer(*model.native, internal);
    }
    Array result;
    result.push(std::move(model), true);
    result.push(std::move(report), true);
    return result;
}

void configure_query(Model &model, ae_int_t k, double epsilon)
{
    alglib::knnrewritekeps(*model.native, k, epsilon);
}

Buffer create_buffer(const Model &model)
{
    Buffer buffer;
    alglib::knncreatebuffer(*model.native, buffer.native);
    buffer.owner = model.native;
    return buffer;
}

Array process(Model &model, Array features, Output output)
{
    real_1d_array values;
    alglib::knnprocess(*model.native, real_vector(features, model.native->c_ptr()->nvars), values);
    return output ? write_vector_buffer(*output, values) : to_ruby(values);
}

Array process_fresh(Model &model, Array features)
{
    real_1d_array values;
    alglib::knnprocessi(*model.native, real_vector(features, model.native->c_ptr()->nvars), values);
    return to_ruby(values);
}

Array process_threadsafe(const Model &model, Buffer &buffer, Array features, Output output)
{
    if (buffer.owner != model.native)
    {
        throw std::invalid_argument("evaluation buffer belongs to a different KNN model");
    }
    real_1d_array values;
    alglib::knntsprocess(*model.native, buffer.native, real_vector(features, model.native->c_ptr()->nvars), values);
    return output ? write_vector_buffer(*output, values) : to_ruby(values);
}

double first_component(Model &model, Array features)
{
    return alglib::knnprocess0(*model.native, real_vector(features, model.native->c_ptr()->nvars));
}

ae_int_t predict_class(Model &model, Array features)
{
    return alglib::knnclassify(*model.native, real_vector(features, model.native->c_ptr()->nvars));
}

real_2d_array read_test_data(const Model &model, Array samples, ae_int_t count)
{
    const auto &state = *model.native->c_ptr();
    const auto data = real_matrix(samples, count, state.nvars + (state.iscls ? 1 : state.nout));
    if (state.iscls)
    {
        validate_labels(data, state.nvars, state.nout);
    }
    return data;
}

template <auto measure>
double error(const Model &model, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    if (n == 0)
    {
        return 0.0;
    }
    return measure(*model.native, read_test_data(model, samples, n), n, alglib::xdefault);
}

knnreport all_errors(const Model &model, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    knnreport report;
    if (n != 0)
    {
        alglib::knnallerrors(*model.native, read_test_data(model, samples, n), n, report);
    }
    return report;
}

std::string serialize(const Model &model)
{
    std::string text;
    alglib::knnserialize(*model.native, text);
    return text;
}

Model unserialize(const std::string &text)
{
    Model model;
    alglib::knnunserialize(text, *model.native);
    const auto &native = *model.native->c_ptr();
    if (native.nvars < (native.isdummy ? 0 : 1) || native.nout < (native.iscls ? 2 : 1) || native.k < 1 ||
        !std::isfinite(native.eps) || native.eps < 0 ||
        (native.iscls && !native.isdummy && native.tree.nx != native.nvars))
    {
        throw std::invalid_argument("invalid serialized KNN model");
    }
    return model;
}
}

void bind_k_nearest_neighbors(Module raw)
{
    define_class_under<knnbuilder>(raw, "KNNBuilder");
    define_class_under<Model>(raw, "KNNModel").define_method("call", &process_fresh, Arg("features"));
    define_class_under<Buffer>(raw, "KNNBuffer");
    define_class_under<knnreport>(raw, "KNNReport")
        .define_method("relclserror", [](const knnreport &report) { return report.relclserror; })
        .define_method("avgce", [](const knnreport &report) { return report.avgce; })
        .define_method("rmserror", [](const knnreport &report) { return report.rmserror; })
        .define_method("avgerror", [](const knnreport &report) { return report.avgerror; })
        .define_method("avgrelerror", [](const knnreport &report) { return report.avgrelerror; });

    const Arg builder("builder"), model("model"), features("features"), samples("samples"), k("k");
    raw.define_module_function("knnbuildercreate", &create)
       .define_module_function("knnbuildersetdatasetreg", &set_regression, builder, samples,
                               Arg("variables") = Length{}, Arg("outputs") = ae_int_t{1}, Arg("n") = Length{})
       .define_module_function("knnbuildersetdatasetcls", &set_classification, builder, samples, Arg("classes"),
                               Arg("variables") = Length{}, Arg("n") = Length{})
       .define_module_function("knnbuildersetnorm", &set_norm, builder, Arg("norm"))
       .define_module_function("knnbuilderbuildknnmodel", &build, builder, k, Arg("epsilon") = 0.0)
       .define_module_function("knnrewritekeps", &configure_query, model, k, Arg("epsilon") = 0.0)
       .define_module_function("knncreatebuffer", &create_buffer, model)
       .define_module_function("knnprocess", &process, model, features, Arg("output") = Output{})
       .define_module_function("knnprocessi", &process_fresh, model, features)
       .define_module_function("knntsprocess", &process_threadsafe, model, Arg("buffer"), features, Arg("output") = Output{})
       .define_module_function("knnprocess0", &first_component, model, features)
       .define_module_function("knnclassify", &predict_class, model, features)
       .define_module_function("knnrelclserror", &error<alglib::knnrelclserror>, model, samples, Arg("n") = Length{})
       .define_module_function("knnavgce", &error<alglib::knnavgce>, model, samples, Arg("n") = Length{})
       .define_module_function("knnrmserror", &error<alglib::knnrmserror>, model, samples, Arg("n") = Length{})
       .define_module_function("knnavgerror", &error<alglib::knnavgerror>, model, samples, Arg("n") = Length{})
       .define_module_function("knnavgrelerror", &error<alglib::knnavgrelerror>, model, samples, Arg("n") = Length{})
       .define_module_function("knnallerrors", &all_errors, model, samples, Arg("n") = Length{})
       .define_module_function("knnserialize", &serialize, model)
       .define_module_function("knnunserialize", &unserialize, Arg("text"));
}
}
