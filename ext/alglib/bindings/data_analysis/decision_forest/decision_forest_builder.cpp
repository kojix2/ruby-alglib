#include "bindings.hpp"
#include "data_analysis/decision_forest/decision_forest.hpp"
#include "support/native_worker.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::decisionforestbuilder;
using alglib::dfreport;
using Length = std::optional<ae_int_t>;

constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

struct Builder
{
    decisionforestbuilder native;
    bool fitting = false;

    Builder() { alglib::dfbuildercreate(native); }

    void require_idle() const
    {
        if (fitting)
        {
            throw std::runtime_error("decision forest builder is fitting");
        }
    }
};

struct FitGuard
{
    Builder &builder;

    explicit FitGuard(Builder &value) : builder(value) { builder.fitting = true; }
    ~FitGuard() { builder.fitting = false; }
};

template <auto function, typename... Arguments>
void configure(Builder &builder, Arguments... arguments)
{
    builder.require_idle();
    function(builder.native, arguments..., alglib::xdefault);
}

void set_random_variables(Builder &builder, ae_int_t count)
{
    configure<alglib::dfbuildersetrndvars>(builder, std::min(count, element_limit));
}

template <auto function>
void set_fraction(Builder &builder, double fraction)
{
    if (!std::isfinite(fraction))
    {
        throw std::invalid_argument("decision forest sampling fraction must be finite");
    }
    configure<function>(builder, std::min(fraction, 1.0));
}

void check_size(ae_int_t rows, ae_int_t features, ae_int_t classes, ae_int_t trees)
{
    if (features >= element_limit || classes > element_limit / 2 ||
        rows > element_limit / std::max(ae_int_t{1}, classes) ||
        trees > element_limit / 6 / std::max(ae_int_t{1}, rows))
    {
        throw std::range_error("decision forest exceeds the native storage range");
    }
}

void set_dataset(Builder &builder, Array samples, ae_int_t classes, Length variables, Length n)
{
    builder.require_idle();
    const auto rows = n.value_or(samples.size());
    if (classes < 1 || rows < 1 || (variables && *variables < 1))
    {
        throw std::invalid_argument("decision forest needs rows, input variables and a positive class count");
    }
    check_size(rows, variables.value_or(0), classes, 1);
    const auto data = real_matrix(samples, rows, variables ? Length{*variables + 1} : Length{});
    const auto features = data.cols() - 1;
    if (features < 1 || !valid_forest_labels(data, features, classes))
    {
        throw std::invalid_argument("invalid decision forest features or class labels");
    }
    builder.require_idle();
    alglib::dfbuildersetdataset(builder.native, data, rows, features, classes);
}

Array build(Builder &builder, ae_int_t trees)
{
    builder.require_idle();
    const auto &state = *builder.native.c_ptr();
    check_size(state.npoints, state.nvars, state.nclasses, trees);
    DecisionForest model;
    dfreport report;
    const FitGuard guard(builder);
    without_gvl([&] { alglib::dfbuilderbuildrandomforest(builder.native, trees, *model.native, report); });
    Array result;
    if (std::isfinite(report.rmserror)) result.push(std::move(model), true);
    else result.push(Object(Qnil));
    result.push(std::move(report), true);
    return result;
}

template <auto progress>
double build_progress(const Builder &builder)
{
    return progress(builder.native, alglib::xdefault);
}

Array legacy_build(Array samples, ae_int_t rows, ae_int_t features, ae_int_t classes, ae_int_t trees,
                   double fraction, Length random_variables)
{
    DecisionForest model;
    dfreport report;
    ae_int_t info = -1;

    if (rows > 0 && features > 0 && classes > 0 && trees > 0 && fraction > 0 && fraction <= 1 &&
        (!random_variables || (*random_variables >= 1 && *random_variables <= features)))
    {
        check_size(rows, features, classes, trees);
        const auto data = real_matrix(samples, rows, features + 1);
        if (!valid_forest_labels(data, features, classes))
        {
            info = -2;
        }
        else if (random_variables)
        {
            alglib::dfbuildrandomdecisionforestx1(data, rows, features, classes, trees, *random_variables,
                                                 fraction, info, *model.native, report);
        }
        else
        {
            alglib::dfbuildrandomdecisionforest(data, rows, features, classes, trees, fraction, info, *model.native, report);
        }
    }

    Array result;
    result.push(info);
    if (info > 0)
    {
        result.push(std::move(model), true);
    }
    else
    {
        result.push(Object(Qnil));
    }
    result.push(std::move(report), true);
    return result;
}
}

void bind_decision_forest_builder(Module raw)
{
    define_class_under<Builder>(raw, "DecisionForestBuilder");
    define_class_under<dfreport>(raw, "DFReport")
        .define_method("success?", [](const dfreport &report) { return std::isfinite(report.rmserror); })
        .define_method("relclserror", [](const dfreport &report) { return report.relclserror; })
        .define_method("avgce", [](const dfreport &report) { return report.avgce; })
        .define_method("rmserror", [](const dfreport &report) { return report.rmserror; })
        .define_method("avgerror", [](const dfreport &report) { return report.avgerror; })
        .define_method("avgrelerror", [](const dfreport &report) { return report.avgrelerror; })
        .define_method("oobrelclserror", [](const dfreport &report) { return report.oobrelclserror; })
        .define_method("oobavgce", [](const dfreport &report) { return report.oobavgce; })
        .define_method("oobrmserror", [](const dfreport &report) { return report.oobrmserror; })
        .define_method("oobavgerror", [](const dfreport &report) { return report.oobavgerror; })
        .define_method("oobavgrelerror", [](const dfreport &report) { return report.oobavgrelerror; })
        .define_method("topvars", [](const dfreport &report) { return to_ruby(report.topvars); })
        .define_method("varimportances", [](const dfreport &report) { return to_ruby(report.varimportances); });

    const Arg builder("builder"), samples("samples"), classes("classes"), variables("variables"), trees("trees");
    raw.define_module_function("dfbuildercreate", [] { return Builder{}; })
       .define_module_function("dfbuildersetdataset", &set_dataset, builder, samples, classes,
                               Arg("variables") = Length{}, Arg("n") = Length{})
       .define_module_function("dfbuildersetrndvars", &set_random_variables, builder, variables)
       .define_module_function("dfbuildersetrndvarsratio", &set_fraction<alglib::dfbuildersetrndvarsratio>,
                               builder, Arg("fraction"))
       .define_module_function("dfbuildersetrndvarsauto", &configure<alglib::dfbuildersetrndvarsauto>, builder)
       .define_module_function("dfbuildersetsubsampleratio", &set_fraction<alglib::dfbuildersetsubsampleratio>,
                               builder, Arg("fraction"))
       .define_module_function("dfbuildersetseed", &configure<alglib::dfbuildersetseed, ae_int_t>, builder, Arg("seed"))
       .define_module_function("dfbuildersetrdfalgo", &configure<alglib::dfbuildersetrdfalgo, ae_int_t>,
                               builder, Arg("algorithm"))
       .define_module_function("dfbuildersetrdfsplitstrength", &configure<alglib::dfbuildersetrdfsplitstrength, ae_int_t>,
                               builder, Arg("strength"))
       .define_module_function("dfbuildersetimportancetrngini", &configure<alglib::dfbuildersetimportancetrngini>, builder)
       .define_module_function("dfbuildersetimportanceoobgini", &configure<alglib::dfbuildersetimportanceoobgini>, builder)
       .define_module_function("dfbuildersetimportancepermutation", &configure<alglib::dfbuildersetimportancepermutation>, builder)
       .define_module_function("dfbuildersetimportancenone", &configure<alglib::dfbuildersetimportancenone>, builder)
       .define_module_function("dfbuilderpeekprogress", &build_progress<alglib::dfbuilderpeekprogress>, builder)
       .define_module_function("dfbuildergetprogress", &build_progress<alglib::dfbuildergetprogress>, builder)
       .define_module_function("dfbuilderbuildrandomforest", &build, builder, trees)
       .define_module_function("dfbuildrandomdecisionforest",
          [](Array data, ae_int_t n, ae_int_t features, ae_int_t nc, ae_int_t nt, double fraction) {
              return legacy_build(data, n, features, nc, nt, fraction, {});
          }, samples, Arg("n"), variables, classes, trees, Arg("fraction"))
       .define_module_function("dfbuildrandomdecisionforestx1",
          [](Array data, ae_int_t n, ae_int_t features, ae_int_t nc, ae_int_t nt, ae_int_t nr, double fraction) {
              return legacy_build(data, n, features, nc, nt, fraction, nr);
          }, samples, Arg("n"), variables, classes, trees, Arg("random_variables"), Arg("fraction"));
}
}
