#include "bindings.hpp"
#include "support/arrays.hpp"
#include "alglibmisc.h"
#include <limits>
#include <memory>
#include <optional>
#include <type_traits>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::xdefault;
using Length = std::optional<ae_int_t>;
using ArrayOutput = std::optional<Array>;

struct KDTree
{
    std::shared_ptr<alglib::kdtree> value = std::make_shared<alglib::kdtree>();
};

struct KDTreeRequestBuffer
{
    alglib::kdtreerequestbuffer value;
    std::shared_ptr<const alglib::kdtree> owner;

    void check_owner(const KDTree &tree) const
    {
        if (owner != tree.value)
        {
            throw std::invalid_argument("request buffer belongs to a different KD tree");
        }
    }
};

ae_int_t point_count(const alglib::real_2d_array &data, Length n)
{
    const ae_int_t count = n.value_or(data.rows());
    if (count < 0 || count > data.rows())
    {
        throw std::invalid_argument("requested point count exceeds the input row count");
    }
    return count;
}

void check_dimensions(ae_int_t nx, ae_int_t ny)
{
    if (nx < 1 || ny < 0 || nx > (std::numeric_limits<ae_int_t>::max() - ny) / 2)
    {
        throw std::invalid_argument("invalid KD-tree coordinate or payload dimensions");
    }
}

KDTree build_tree(Array points, ae_int_t nx, ae_int_t ny, ae_int_t norm, Length n)
{
    check_dimensions(nx, ny);
    const auto data = real_matrix(points);
    KDTree tree;
    alglib::kdtreebuild(data, point_count(data, n), nx, ny, norm, *tree.value);
    return tree;
}

KDTree build_tagged_tree(Array points, Array tags, ae_int_t nx, ae_int_t ny, ae_int_t norm, Length n)
{
    check_dimensions(nx, ny);
    const auto data = real_matrix(points);
    const ae_int_t count = point_count(data, n);
    const auto labels = integer_vector(tags, count);
    KDTree tree;
    alglib::kdtreebuildtagged(data, labels, count, nx, ny, norm, *tree.value);
    return tree;
}

KDTreeRequestBuffer create_request_buffer(const KDTree &tree)
{
    KDTreeRequestBuffer buffer;
    alglib::kdtreecreaterequestbuffer(*tree.value, buffer.value);
    buffer.owner = tree.value;
    return buffer;
}

template <typename... Args>
using Query = ae_int_t (*)(alglib::kdtree &, const alglib::real_1d_array &, Args..., alglib::xparams);

template <typename... Args>
using BufferedQuery = ae_int_t (*)(const alglib::kdtree &, alglib::kdtreerequestbuffer &,
                                   const alglib::real_1d_array &, Args..., alglib::xparams);

template <typename Parameter, Query<Parameter, bool> query>
ae_int_t search(KDTree &tree, Array point, Parameter parameter, bool self_match)
{
    return query(*tree.value, real_vector(point), parameter, self_match, xdefault);
}

template <typename Parameter, BufferedQuery<Parameter, bool> query>
ae_int_t buffered_search(const KDTree &tree, KDTreeRequestBuffer &buffer, Array point,
                         Parameter parameter, bool self_match)
{
    buffer.check_owner(tree);
    return query(*tree.value, buffer.value, real_vector(point), parameter, self_match, xdefault);
}

ae_int_t approximate_search(KDTree &tree, Array point, ae_int_t k, double eps, bool self_match)
{
    return alglib::kdtreequeryaknn(*tree.value, real_vector(point), k, self_match, eps);
}

ae_int_t buffered_approximate_search(const KDTree &tree, KDTreeRequestBuffer &buffer, Array point,
                                     ae_int_t k, double eps, bool self_match)
{
    buffer.check_owner(tree);
    return alglib::kdtreetsqueryaknn(*tree.value, buffer.value, real_vector(point), k, self_match, eps);
}

ae_int_t box_search(KDTree &tree, Array minimum, Array maximum)
{
    return alglib::kdtreequerybox(*tree.value, real_vector(minimum), real_vector(maximum));
}

ae_int_t buffered_box_search(const KDTree &tree, KDTreeRequestBuffer &buffer, Array minimum, Array maximum)
{
    buffer.check_owner(tree);
    return alglib::kdtreetsquerybox(*tree.value, buffer.value, real_vector(minimum), real_vector(maximum));
}

Array copy_array(const Array &value)
{
    return Array(Rice::detail::protect(rb_ary_dup, value.value()));
}

bool fits(const Array &output, const Array &result, bool matrix)
{
    if (output.size() < result.size())
    {
        return false;
    }
    if (matrix && result.size() != 0)
    {
        const auto columns = Array(result[0]).size();
        for (long i = 0; i < result.size(); ++i)
        {
            const auto row = output[i];
            if (row.rb_type() != RUBY_T_ARRAY || Array(row).size() < columns)
            {
                return false;
            }
        }
    }
    return true;
}

Array store_result(const Array &result, const ArrayOutput &output, bool matrix)
{
    if (!output)
    {
        return result;
    }
    if (result.size() == 0)
    {
        return *output;
    }

    Array updated = result;
    if (fits(*output, result, matrix))
    {
        updated = copy_array(*output);
        for (long i = 0; i < result.size(); ++i)
        {
            if (matrix)
            {
                Array row = copy_array(Array(updated[i]));
                const Array values(result[i]);
                for (long j = 0; j < values.size(); ++j)
                {
                    row[j] = values[j];
                }
                updated[i] = row;
            }
            else
            {
                updated[i] = result[i];
            }
        }
    }
    Rice::detail::protect(rb_ary_replace, output->value(), updated.value());
    return *output;
}

template <typename Output, void (*extract)(const alglib::kdtree &, Output &, alglib::xparams)>
Array results(const KDTree &tree, ArrayOutput output)
{
    Output values;
    extract(*tree.value, values, xdefault);
    return store_result(to_ruby(values), output, std::is_same_v<Output, alglib::real_2d_array>);
}

template <typename Output, void (*extract)(const alglib::kdtree &, Output &, alglib::xparams)>
Array fresh_results(const KDTree &tree)
{
    return results<Output, extract>(tree, std::nullopt);
}

template <typename Output, void (*extract)(const alglib::kdtree &, const alglib::kdtreerequestbuffer &,
                                           Output &, alglib::xparams)>
Array buffered_results(const KDTree &tree, const KDTreeRequestBuffer &buffer, ArrayOutput output)
{
    buffer.check_owner(tree);
    Output values;
    extract(*tree.value, buffer.value, values, xdefault);
    return store_result(to_ruby(values), output, std::is_same_v<Output, alglib::real_2d_array>);
}

std::string serialize(const KDTree &tree)
{
    std::string text;
    alglib::kdtreeserialize(*tree.value, text);
    return text;
}

KDTree unserialize(const std::string &text)
{
    KDTree tree;
    alglib::kdtreeunserialize(text, *tree.value);
    return tree;
}
}

void bind_kd_tree(Module raw)
{
    using alglib::integer_1d_array;
    using alglib::real_1d_array;
    using alglib::real_2d_array;
    const auto self_match = Arg("self_match") = true;
    const auto output = Arg("output") = ArrayOutput{};

    define_class_under<KDTree>(raw, "KDTree");
    define_class_under<KDTreeRequestBuffer>(raw, "KDTreeRequestBuffer");

    raw.define_module_function("kdtreebuild", &build_tree,
                               Arg("points"), Arg("nx"), Arg("ny"), Arg("norm"), Arg("n") = Length{})
       .define_module_function("kdtreebuildtagged", &build_tagged_tree,
                               Arg("points"), Arg("tags"), Arg("nx"), Arg("ny"), Arg("norm"), Arg("n") = Length{})
       .define_module_function("kdtreecreaterequestbuffer", &create_request_buffer, Arg("tree"))
       .define_module_function("kdtreequeryknn", &search<ae_int_t, alglib::kdtreequeryknn>,
                               Arg("tree"), Arg("point"), Arg("k"), self_match)
       .define_module_function("kdtreequeryrnn", &search<double, alglib::kdtreequeryrnn>,
                               Arg("tree"), Arg("point"), Arg("radius"), self_match)
       .define_module_function("kdtreequeryrnnu", &search<double, alglib::kdtreequeryrnnu>,
                               Arg("tree"), Arg("point"), Arg("radius"), self_match)
       .define_module_function("kdtreequeryaknn", &approximate_search,
                               Arg("tree"), Arg("point"), Arg("k"), Arg("eps"), self_match)
       .define_module_function("kdtreequerybox", &box_search, Arg("tree"), Arg("minimum"), Arg("maximum"))
       .define_module_function("kdtreetsqueryknn", &buffered_search<ae_int_t, alglib::kdtreetsqueryknn>,
                               Arg("tree"), Arg("buffer"), Arg("point"), Arg("k"), self_match)
       .define_module_function("kdtreetsqueryrnn", &buffered_search<double, alglib::kdtreetsqueryrnn>,
                               Arg("tree"), Arg("buffer"), Arg("point"), Arg("radius"), self_match)
       .define_module_function("kdtreetsqueryrnnu", &buffered_search<double, alglib::kdtreetsqueryrnnu>,
                               Arg("tree"), Arg("buffer"), Arg("point"), Arg("radius"), self_match)
       .define_module_function("kdtreetsqueryaknn", &buffered_approximate_search,
                               Arg("tree"), Arg("buffer"), Arg("point"), Arg("k"), Arg("eps"), self_match)
       .define_module_function("kdtreetsquerybox", &buffered_box_search,
                               Arg("tree"), Arg("buffer"), Arg("minimum"), Arg("maximum"))
       .define_module_function("kdtreequeryresultsx", &results<real_2d_array, alglib::kdtreequeryresultsx>,
                               Arg("tree"), output)
       .define_module_function("kdtreequeryresultsxy", &results<real_2d_array, alglib::kdtreequeryresultsxy>,
                               Arg("tree"), output)
       .define_module_function("kdtreequeryresultstags", &results<integer_1d_array, alglib::kdtreequeryresultstags>,
                               Arg("tree"), output)
       .define_module_function("kdtreequeryresultsdistances", &results<real_1d_array, alglib::kdtreequeryresultsdistances>,
                               Arg("tree"), output)
       .define_module_function("kdtreequeryresultsxi", &fresh_results<real_2d_array, alglib::kdtreequeryresultsxi>, Arg("tree"))
       .define_module_function("kdtreequeryresultsxyi", &fresh_results<real_2d_array, alglib::kdtreequeryresultsxyi>, Arg("tree"))
       .define_module_function("kdtreequeryresultstagsi", &fresh_results<integer_1d_array, alglib::kdtreequeryresultstagsi>, Arg("tree"))
       .define_module_function("kdtreequeryresultsdistancesi", &fresh_results<real_1d_array, alglib::kdtreequeryresultsdistancesi>, Arg("tree"))
       .define_module_function("kdtreetsqueryresultsx", &buffered_results<real_2d_array, alglib::kdtreetsqueryresultsx>,
                               Arg("tree"), Arg("buffer"), output)
       .define_module_function("kdtreetsqueryresultsxy", &buffered_results<real_2d_array, alglib::kdtreetsqueryresultsxy>,
                               Arg("tree"), Arg("buffer"), output)
       .define_module_function("kdtreetsqueryresultstags", &buffered_results<integer_1d_array, alglib::kdtreetsqueryresultstags>,
                               Arg("tree"), Arg("buffer"), output)
       .define_module_function("kdtreetsqueryresultsdistances", &buffered_results<real_1d_array, alglib::kdtreetsqueryresultsdistances>,
                               Arg("tree"), Arg("buffer"), output)
       .define_module_function("kdtreeserialize", &serialize, Arg("tree"))
       .define_module_function("kdtreeunserialize", &unserialize, Arg("text"));
}
}
