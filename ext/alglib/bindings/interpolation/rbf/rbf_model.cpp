#include "bindings.hpp"
#include "interpolation/rbf/rbf_model.hpp"
#include "support/arrays.hpp"
#include "support/native_worker.hpp"
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::rbfmodel;
using alglib::rbfreport;
using alglib::real_1d_array;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

constexpr auto element_limit = std::numeric_limits<ae_int_t>::max() / static_cast<ae_int_t>(sizeof(double));

void check_dimensions(ae_int_t nx, ae_int_t ny)
{
    if (nx <= 0 || ny <= 0 || nx >= element_limit || nx + 1 > element_limit / ny)
    {
        throw std::invalid_argument("invalid RBF input or output dimension");
    }
}

RBFModel create(ae_int_t nx, ae_int_t ny)
{
    check_dimensions(nx, ny);
    RBFModel model;
    alglib::rbfcreate(nx, ny, *model.native);
    return model;
}

template <auto function, typename... Args>
void configure(RBFModel &model, Args... args)
{
    model.require_available();
    function(*model.native, args..., alglib::xdefault);
}

void set_qnn(RBFModel &model, double q, double z)
{
    model.require_available();
    alglib::rbfsetalgoqnn(*model.native, q, z);
}

void set_multilayer(RBFModel &model, double radius, ae_int_t layers, double penalty)
{
    model.require_available();
    alglib::rbfsetalgomultilayer(*model.native, radius, layers, penalty);
}

void set_thin_plate(RBFModel &model, double penalty)
{
    model.require_available();
    alglib::rbfsetalgothinplatespline(*model.native, penalty);
}

void set_multiquadric_manual(RBFModel &model, double alpha, double penalty)
{
    model.require_available();
    alglib::rbfsetalgomultiquadricmanual(*model.native, alpha, penalty);
}

void set_multiquadric_auto(RBFModel &model, double penalty)
{
    model.require_available();
    alglib::rbfsetalgomultiquadricauto(*model.native, penalty);
}

void set_biharmonic(RBFModel &model, double penalty)
{
    model.require_available();
    alglib::rbfsetalgobiharmonic(*model.native, penalty);
}

struct Dataset
{
    real_2d_array points;
    ae_int_t count;
};

Dataset read_points(const RBFModel &model, Array input, Length n)
{
    const auto &state = *model.native->c_ptr();
    const auto width = state.nx + state.ny;
    const auto rows = n.value_or(input.size());
    if (rows > element_limit / width)
    {
        throw std::range_error("RBF dataset exceeds the native storage range");
    }
    return {real_matrix(input, rows, width), rows};
}

void set_points(RBFModel &model, Array input, Length n)
{
    model.require_available();
    const auto data = read_points(model, input, n);
    model.require_available();
    alglib::rbfsetpoints(*model.native, data.points, data.count);
}

void set_scaled_points(RBFModel &model, Array input, Array scale, Length n)
{
    model.require_available();
    const auto data = read_points(model, input, n);
    const auto scales = real_vector(scale, model.native->c_ptr()->nx);
    model.require_available();
    alglib::rbfsetpointsandscales(*model.native, data.points, data.count, scales);
}

struct BuildGuard
{
    RBFModel &model;

    ~BuildGuard() { model.building.reset(); }
};

rbfreport build(RBFModel &model)
{
    model.require_available();
    // Build a replacement so failed builds leave the fitted model and its buffers usable.
    const auto working = std::make_shared<rbfmodel>(*model.native);
    rbfreport report;
    {
        const BuildGuard guard{model};
        model.building = working;
        without_gvl([&] { alglib::rbfbuildmodel(*working, report); });
    }
    model.last_progress = alglib::rbfpeekprogress(*working);
    if (report.terminationtype > 0 && report.terminationtype != 8)
    {
        model.native = working;
    }
    return report;
}

double progress(const RBFModel &model)
{
    if (model.building)
    {
        return alglib::rbfpeekprogress(*model.building);
    }
    return model.last_progress;
}

void terminate(RBFModel &model)
{
    if (model.building)
    {
        alglib::rbfrequesttermination(*model.building);
    }
}

Array calculate(RBFModel &model, Array point)
{
    const auto coordinates = model.read_point(point);
    real_1d_array output;
    alglib::rbfcalc(*model.native, coordinates, output);
    return to_ruby(output);
}

ae_int_t version(RBFModel &model)
{
    model.require_available();
    return alglib::rbfgetmodelversion(*model.native);
}

Array unpack(RBFModel &model)
{
    model.require_available();
    ae_int_t nx = 0, ny = 0, centers = 0, version = 0;
    real_2d_array weights, polynomial;
    alglib::rbfunpack(*model.native, nx, ny, weights, centers, polynomial, version);
    Array result;
    result.push(nx);
    result.push(ny);
    result.push(to_ruby(weights));
    result.push(centers);
    result.push(to_ruby(polynomial));
    result.push(version);
    return result;
}

std::string serialize(const RBFModel &model)
{
    model.require_available();
    std::string text;
    alglib::rbfserialize(*model.native, text);
    return text;
}

RBFModel unserialize(const std::string &text)
{
    RBFModel model;
    alglib::rbfunserialize(text, *model.native);
    const auto &state = *model.native->c_ptr();
    check_dimensions(state.nx, state.ny);
    return model;
}
}

void bind_rbf_model(Module raw)
{
    define_class_under<RBFModel>(raw, "RBFModel").define_method("call", &calculate, Arg("point"));
    define_class_under<rbfreport>(raw, "RBFReport")
        .define_method("terminationtype", [](const rbfreport &report) { return report.terminationtype; })
        .define_method("rmserror", [](const rbfreport &report) { return report.rmserror; })
        .define_method("maxerror", [](const rbfreport &report) { return report.maxerror; })
        .define_method("arows", [](const rbfreport &report) { return report.arows; })
        .define_method("acols", [](const rbfreport &report) { return report.acols; })
        .define_method("annz", [](const rbfreport &report) { return report.annz; })
        .define_method("iterationscount", [](const rbfreport &report) { return report.iterationscount; })
        .define_method("nmv", [](const rbfreport &report) { return report.nmv; });

    const Arg model("model"), points("points");
    raw.define_module_function("rbfcreate", &create, Arg("nx"), Arg("ny") = ae_int_t{1})
       .define_module_function("rbfsetpoints", &set_points, model, points, Arg("n") = Length{})
       .define_module_function("rbfsetpointsandscales", &set_scaled_points, model, points, Arg("scale"), Arg("n") = Length{})
       .define_module_function("rbfsetalgoqnn", &set_qnn, model, Arg("q") = 1.0, Arg("z") = 5.0)
       .define_module_function("rbfsetalgomultilayer", &set_multilayer,
                               model, Arg("radius"), Arg("layers"), Arg("penalty") = 0.01)
       .define_module_function("rbfsetalgohierarchical", &configure<alglib::rbfsetalgohierarchical, double, ae_int_t, double>,
                               model, Arg("radius"), Arg("layers"), Arg("penalty"))
       .define_module_function("rbfsetalgothinplatespline", &set_thin_plate, model, Arg("penalty") = 0.0)
       .define_module_function("rbfsetalgomultiquadricmanual", &set_multiquadric_manual, model, Arg("alpha"), Arg("penalty") = 0.0)
       .define_module_function("rbfsetalgomultiquadricauto", &set_multiquadric_auto, model, Arg("penalty") = 0.0)
       .define_module_function("rbfsetalgobiharmonic", &set_biharmonic, model, Arg("penalty") = 0.0)
       .define_module_function("rbfsetlinterm", &configure<alglib::rbfsetlinterm>, model)
       .define_module_function("rbfsetconstterm", &configure<alglib::rbfsetconstterm>, model)
       .define_module_function("rbfsetzeroterm", &configure<alglib::rbfsetzeroterm>, model)
       .define_module_function("rbfsetv2bf", &configure<alglib::rbfsetv2bf, ae_int_t>, model, Arg("basis_function"))
       .define_module_function("rbfsetv2its", &configure<alglib::rbfsetv2its, ae_int_t>, model, Arg("max_iterations"))
       .define_module_function("rbfsetv2supportr", &configure<alglib::rbfsetv2supportr, double>, model, Arg("radius"))
       .define_module_function("rbfsetv3tol", &configure<alglib::rbfsetv3tol, double>, model, Arg("tolerance"))
       .define_module_function("rbfsetfastevaltol", &configure<alglib::rbfsetfastevaltol, double>, model, Arg("tolerance"))
       .define_module_function("rbfbuildmodel", &build, model)
       .define_module_function("rbfpeekprogress", &progress, model)
       .define_module_function("rbfrequesttermination", &terminate, model)
       .define_module_function("rbfcalc", &calculate, model, Arg("point"))
       .define_module_function("rbfunpack", &unpack, model)
       .define_module_function("rbfgetmodelversion", &version, model)
       .define_module_function("rbfserialize", &serialize, model)
       .define_module_function("rbfunserialize", &unserialize, Arg("text"));
}
}
