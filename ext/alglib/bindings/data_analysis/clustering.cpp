#include "bindings.hpp"
#include "dataanalysis.h"
#include "support/numerical_results.hpp"
#include <cmath>
#include <limits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::ahcreport;
using alglib::clusterizerstate;
using alglib::integer_1d_array;
using alglib::kmeansreport;
using alglib::real_2d_array;
using Length = std::optional<ae_int_t>;

struct Dataset
{
    real_2d_array points;
    ae_int_t count;
    ae_int_t features;
};

Dataset read_points(Array points, Length count, Length features)
{
    const auto rows = count.value_or(points.size());
    auto values = real_matrix(points, count, features);
    return {values, rows, features.value_or(values.cols())};
}

void check_distance_storage(ae_int_t count)
{
    constexpr auto maximum = std::numeric_limits<ae_int_t>::max();
    if (count > 0 && count > (maximum - 64) / (sizeof(double) + 64) / count)
    {
        throw std::range_error("distance matrix exceeds the native storage range");
    }
}

bool squared_distances_fit(const alglib_impl::ae_matrix &points, ae_int_t rows, ae_int_t columns)
{
    if (rows == 0 || columns == 0) return true;

    // Both centroid sums and sums of squared distances must fit below ALGLIB's
    // finite sentinel, including when two coordinates have opposite signs.
    const double limit = std::sqrt(alglib::maxrealnumber / static_cast<double>(rows) /
                                   static_cast<double>(columns)) / 4.0;
    for (ae_int_t i = 0; i < rows; ++i)
    {
        for (ae_int_t j = 0; j < columns; ++j)
        {
            if (std::abs(points.ptr.pp_double[i][j]) > limit) return false;
        }
    }
    return true;
}

clusterizerstate create()
{
    clusterizerstate state;
    alglib::clusterizercreate(state);
    return state;
}

void set_points(clusterizerstate &state, Array points, ae_int_t metric, Length count, Length features)
{
    const auto data = read_points(points, count, features);
    alglib::clusterizersetpoints(state, data.points, data.count, data.features, metric);
}

void set_distances(clusterizerstate &state, Array distances, bool upper, Length size)
{
    const auto n = size.value_or(distances.size());
    check_matrix_block(distances, {n, n, 0, 0});
    check_distance_storage(n);
    real_2d_array matrix;
    matrix.setlength(n, n);
    for (ae_int_t row_index = 0; row_index < n; ++row_index)
    {
        const Array row(distances[row_index]);
        if (!size && row.size() != n)
        {
            throw std::invalid_argument("distance matrix must be square when n is omitted");
        }
        const auto start = upper ? row_index + 1 : 0;
        const auto end = upper ? n : row_index;
        for (ae_int_t column = start; column < end; ++column)
        {
            const auto d = Rice::detail::From_Ruby<double>().convert(row[column].value());
            if (!std::isfinite(d) || d < 0)
            {
                throw std::invalid_argument("distances must be finite and nonnegative");
            }
            matrix[row_index][column] = d;
            matrix[column][row_index] = d;
        }
        matrix[row_index][row_index] = 0.0;
    }
    alglib::clusterizersetdistances(state, matrix, n, upper);
}

template <auto method, typename... Args>
void configure(clusterizerstate &state, Args... values)
{
    method(state, values..., alglib::xdefault);
}

ahcreport hierarchical(clusterizerstate &state)
{
    const auto &native = *state.c_ptr();
    check_distance_storage(native.npoints);
    ahcreport report;
    if (native.disttype == -1)
    {
        // ALGLIB updates the distance matrix during merges. Reuse the original distances on later runs.
        clusterizerstate working(state);
        alglib::clusterizerrunahc(working, report);
    }
    else
    {
        if (native.npoints > 1 && !squared_distances_fit(native.xy, native.npoints, native.nfeatures))
        {
            report.terminationtype = nonfinite_termination;
            report.npoints = native.npoints;
            return report;
        }
        alglib::clusterizerrunahc(state, report);
    }
    if (report.terminationtype > 0 && !finite_vector(report.mergedist))
    {
        report.terminationtype = nonfinite_termination;
    }
    return report;
}

kmeansreport kmeans(clusterizerstate &state, ae_int_t k)
{
    const auto &native = *state.c_ptr();
    kmeansreport report;
    if (native.disttype == 2 && native.npoints > 1 && k > 0 && k <= native.npoints &&
        !squared_distances_fit(native.xy, native.npoints, native.nfeatures))
    {
        report.terminationtype = nonfinite_termination;
        report.npoints = native.npoints;
        report.nfeatures = native.nfeatures;
        report.iterationscount = 0;
        report.energy = 0.0;
        report.k = k;
        return report;
    }
    alglib::clusterizerrunkmeans(state, k, report);
    if (report.terminationtype > 0 && (!std::isfinite(report.energy) || !finite_matrix(report.c)))
    {
        report.terminationtype = nonfinite_termination;
    }
    return report;
}

Array distances(Array points, ae_int_t metric, Length count, Length features)
{
    const auto data = read_points(points, count, features);
    check_distance_storage(data.count);
    real_2d_array matrix;
    alglib::clusterizergetdistances(data.points, data.count, data.features, metric, matrix);
    return to_ruby(matrix);
}

Array get_clusters(const ahcreport &report, ae_int_t count)
{
    integer_1d_array assignments, tree_indices;
    alglib::clusterizergetkclusters(report, count, assignments, tree_indices);
    Array result;
    result.push(to_ruby(assignments));
    result.push(to_ruby(tree_indices));
    return result;
}

template <auto function>
Array threshold_clusters(const ahcreport &report, double threshold)
{
    ae_int_t count = 0;
    integer_1d_array assignments, tree_indices;
    function(report, threshold, count, assignments, tree_indices, alglib::xdefault);
    Array result;
    result.push(count);
    result.push(to_ruby(assignments));
    result.push(to_ruby(tree_indices));
    return result;
}

Array kmeans_generate(Array points, ae_int_t k, ae_int_t restarts, Length n, Length dimensions)
{
    const auto data = read_points(points, n, dimensions);
    ae_int_t info = 0;
    real_2d_array centers;
    integer_1d_array assignments;
    if (data.count > 1 && k > 0 && k <= data.count &&
        !squared_distances_fit(*data.points.c_ptr(), data.count, data.features))
    {
        info = nonfinite_termination;
    }
    else
    {
        alglib::kmeansgenerate(data.points, data.count, data.features, k, restarts, info, centers, assignments);
    }
    Array result;
    result.push(info);
    result.push(to_ruby(centers));
    result.push(to_ruby(assignments));
    return result;
}
}

void bind_clustering(Module raw)
{
    define_class_under<clusterizerstate>(raw, "ClusterizerState");
    define_class_under<ahcreport>(raw, "AHCReport")
        .define_method("terminationtype", [](const ahcreport &report) { return report.terminationtype; })
        .define_method("npoints", [](const ahcreport &report) { return report.npoints; })
        .define_method("p", [](const ahcreport &report) { return to_ruby(report.p); })
        .define_method("z", [](const ahcreport &report) { return to_ruby(report.z); })
        .define_method("pz", [](const ahcreport &report) { return to_ruby(report.pz); })
        .define_method("pm", [](const ahcreport &report) { return to_ruby(report.pm); })
        .define_method("mergedist", [](const ahcreport &report) { return to_ruby(report.mergedist); });
    define_class_under<kmeansreport>(raw, "KMeansReport")
        .define_method("terminationtype", [](const kmeansreport &report) { return report.terminationtype; })
        .define_method("npoints", [](const kmeansreport &report) { return report.npoints; })
        .define_method("nfeatures", [](const kmeansreport &report) { return report.nfeatures; })
        .define_method("iterationscount", [](const kmeansreport &report) { return report.iterationscount; })
        .define_method("energy", [](const kmeansreport &report) { return report.energy; })
        .define_method("k", [](const kmeansreport &report) { return report.k; })
        .define_method("c", [](const kmeansreport &report) { return to_ruby(report.c); })
        .define_method("cidx", [](const kmeansreport &report) { return to_ruby(report.cidx); });

    const Arg state("state"), points("points"), report("report"), k("k");
    raw.define_module_function("clusterizercreate", &create)
       .define_module_function("clusterizersetpoints", &set_points, state, points,
                               Arg("metric") = ae_int_t{2}, Arg("n") = Length{}, Arg("features") = Length{})
       .define_module_function("clusterizersetdistances", &set_distances, state, Arg("distances"), Arg("upper"), Arg("n") = Length{})
       .define_module_function("clusterizersetahcalgo", &configure<alglib::clusterizersetahcalgo, ae_int_t>, state, Arg("algorithm"))
       .define_module_function("clusterizersetkmeanslimits", &configure<alglib::clusterizersetkmeanslimits, ae_int_t, ae_int_t>,
                               state, Arg("restarts"), Arg("max_iterations") = ae_int_t{0})
       .define_module_function("clusterizersetkmeansinit", &configure<alglib::clusterizersetkmeansinit, ae_int_t>, state, Arg("algorithm"))
       .define_module_function("clusterizersetseed", &configure<alglib::clusterizersetseed, ae_int_t>, state, Arg("seed"))
       .define_module_function("clusterizerrunahc", &hierarchical, state)
       .define_module_function("clusterizerrunkmeans", &kmeans, state, k)
       .define_module_function("clusterizergetdistances", &distances,
                               points, Arg("metric") = ae_int_t{2}, Arg("n") = Length{}, Arg("features") = Length{})
       .define_module_function("clusterizergetkclusters", &get_clusters, report, k)
       .define_module_function("clusterizerseparatedbydist", &threshold_clusters<alglib::clusterizerseparatedbydist>, report, Arg("threshold"))
       .define_module_function("clusterizerseparatedbycorr", &threshold_clusters<alglib::clusterizerseparatedbycorr>, report, Arg("threshold"))
       .define_module_function("kmeansgenerate", &kmeans_generate,
                               points, k, Arg("restarts") = ae_int_t{1}, Arg("n") = Length{}, Arg("features") = Length{});
}
}
