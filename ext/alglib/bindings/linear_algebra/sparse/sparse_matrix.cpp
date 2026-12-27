#include "bindings.hpp"
#include "linear_algebra/sparse/sparse_inputs.hpp"
#include "support/arrays.hpp"
#include "support/default_parameters.hpp"
#include "linalg.h"
#include <limits>
#include <optional>
#include <vector>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::integer_1d_array;
using alglib::real_1d_array;
using alglib::real_2d_array;
using alglib::sparsematrix;
using Length = std::optional<ae_int_t>;

template <typename... Args>
using Builder = void (*)(Args..., sparsematrix &, alglib::xparams);

void require_distinct(const sparsematrix &source, const sparsematrix &target)
{
    if (&source == &target)
    {
        throw std::invalid_argument("source and destination sparse matrices must be distinct");
    }
}

void create_hash_buffer(ae_int_t rows, ae_int_t columns, sparsematrix &matrix, Length capacity)
{
    if (capacity)
    {
        alglib::sparsecreatebuf(rows, columns, *capacity, matrix);
    }
    else
    {
        alglib::sparsecreatebuf(rows, columns, matrix);
    }
}

sparsematrix create_hash(ae_int_t rows, ae_int_t columns, Length capacity)
{
    sparsematrix matrix;
    if (capacity)
    {
        alglib::sparsecreate(rows, columns, *capacity, matrix);
    }
    else
    {
        alglib::sparsecreate(rows, columns, matrix);
    }
    return matrix;
}

template <Builder<ae_int_t, ae_int_t, const integer_1d_array &> function>
void create_crs_into(ae_int_t rows, ae_int_t columns, Array counts, sparsematrix &matrix)
{
    const auto values = integer_vector(counts, rows);
    ae_int_t total = 0;
    for (ae_int_t row = 0; row < rows; ++row)
    {
        const auto count = values[row];
        if (count < 0 || count > columns || count > std::numeric_limits<ae_int_t>::max() - total)
        {
            throw std::invalid_argument("invalid nonzero count for a CRS row");
        }
        total += count;
    }
    function(rows, columns, values, matrix, alglib::xdefault);
}

sparsematrix create_crs(ae_int_t rows, ae_int_t columns, Array counts)
{
    sparsematrix matrix;
    create_crs_into<alglib::sparsecreatecrs>(rows, columns, counts, matrix);
    return matrix;
}

template <Builder<const real_2d_array &, ae_int_t, ae_int_t> function>
void create_from_dense_into(Array input, sparsematrix &matrix, Length rows, Length columns)
{
    const auto data = real_matrix(input);
    function(data, rows.value_or(data.rows()), columns.value_or(data.cols()), matrix, alglib::xdefault);
}

sparsematrix create_from_dense(Array input, Length rows, Length columns)
{
    sparsematrix matrix;
    create_from_dense_into<alglib::sparsecreatecrsfromdense>(input, matrix, rows, columns);
    return matrix;
}

template <Builder<const real_1d_array &, ae_int_t, ae_int_t> function>
void create_from_flat_into(Array input, ae_int_t rows, ae_int_t columns, sparsematrix &matrix)
{
    if (rows <= 0 || columns <= 0 || rows > static_cast<ae_int_t>(input.size()) / columns)
    {
        throw std::invalid_argument("requested sparse dimensions exceed the row-major array");
    }
    const auto data = real_vector(input, rows * columns);
    function(data, rows, columns, matrix, alglib::xdefault);
}

sparsematrix create_from_flat(Array input, ae_int_t rows, ae_int_t columns)
{
    sparsematrix matrix;
    create_from_flat_into<alglib::sparsecreatecrsfromdensev>(input, rows, columns, matrix);
    return matrix;
}

template <Builder<ae_int_t, ae_int_t, const integer_1d_array &, const integer_1d_array &> function>
void create_skyline_into(ae_int_t rows, ae_int_t columns, Array lower, Array upper, sparsematrix &matrix)
{
    function(rows, columns, integer_vector(lower, rows), integer_vector(upper, columns), matrix, alglib::xdefault);
}

sparsematrix create_skyline(ae_int_t rows, ae_int_t columns, Array lower, Array upper)
{
    sparsematrix matrix;
    create_skyline_into<alglib::sparsecreatesks>(rows, columns, lower, upper, matrix);
    return matrix;
}

template <auto function, typename... Args>
sparsematrix create_matrix(Args... args)
{
    sparsematrix matrix;
    function(args..., matrix, alglib::xdefault);
    return matrix;
}

template <Builder<const sparsematrix &> function>
void copy_into(const sparsematrix &source, sparsematrix &target)
{
    require_distinct(source, target);
    function(source, target, alglib::xdefault);
}

void convert_into(const sparsematrix &source, ae_int_t format, sparsematrix &target)
{
    require_distinct(source, target);
    alglib::sparsecopytobuf(source, format, target);
}

void copy_transposed_triangle_into(const sparsematrix &source, ae_int_t triangle, sparsematrix &target)
{
    require_distinct(source, target);
    alglib::sparsecopytransposecrsxbuf(source, triangle, target);
}

void copy_range_into(const sparsematrix &source, ae_int_t first, ae_int_t last, sparsematrix &target)
{
    require_distinct(source, target);
    alglib::sparsecreatecrsfromcrsrangebuf(source, first, last, target);
}

void append_matrix(sparsematrix &target, const sparsematrix &source)
{
    require_distinct(source, target);
    alglib::sparseappendmatrix(target, source);
}

void append_compressed_row(sparsematrix &matrix, Array columns, Array values, Length n)
{
    if (!n && columns.size() != values.size())
    {
        throw std::invalid_argument("column and value arrays must have the same length when nz is omitted");
    }
    const ae_int_t count = n.value_or(columns.size());
    const auto positions = integer_vector(columns, count);
    const auto entries = real_vector(values, count);
    alglib::sparseappendcompressedrow(matrix, positions, entries, count);
}

Array get_row(const sparsematrix &matrix, ae_int_t row)
{
    require_initialized_crs(matrix);
    real_1d_array values;
    alglib::sparsegetrow(matrix, row, values);
    return to_ruby(values);
}

Array get_compressed_row(const sparsematrix &matrix, ae_int_t row)
{
    require_initialized_crs(matrix);
    integer_1d_array columns;
    real_1d_array values;
    ae_int_t count;
    alglib::sparsegetcompressedrow(matrix, row, columns, values, count);

    Array indices = array_with_capacity(count);
    for (ae_int_t i = 0; i < count; ++i)
    {
        indices.push(columns[i]);
    }
    Array result;
    result.push(indices);
    result.push(to_ruby(values, count));
    return result;
}

double get_diagonal(const sparsematrix &matrix, ae_int_t index)
{
    require_initialized_crs(matrix);
    return alglib::sparsegetdiagonal(matrix, index);
}

Array enumerate(const sparsematrix &matrix)
{
    ae_int_t first = 0;
    ae_int_t second = 0;
    ae_int_t row, column;
    double value;
    Array result;
    while (alglib::sparseenumerate(matrix, first, second, row, column, value))
    {
        Array entry;
        entry.push(row);
        entry.push(column);
        entry.push(value);
        result.push(entry);
    }
    return result;
}

template <Builder<const sparsematrix &, bool, const integer_1d_array &> function>
void permute_into(const sparsematrix &source, bool upper, Array permutation, sparsematrix &target)
{
    require_distinct(source, target);
    const auto size = alglib::sparsegetnrows(source);
    const auto indices = integer_vector(permutation, size);
    std::vector<bool> used(size);
    for (ae_int_t i = 0; i < size; ++i)
    {
        if (indices[i] < 0 || indices[i] >= size || used[indices[i]])
        {
            throw std::invalid_argument("permutation must contain each matrix index exactly once");
        }
        used[indices[i]] = true;
    }
    function(source, upper, indices, target, alglib::xdefault);
}

template <Builder<const sparsematrix &, bool, const integer_1d_array &> function>
sparsematrix permute(const sparsematrix &source, bool upper, Array permutation)
{
    sparsematrix target;
    permute_into<function>(source, upper, permutation, target);
    return target;
}

void merge_patterns(const sparsematrix &left, const sparsematrix &right, sparsematrix &target)
{
    require_distinct(left, target);
    require_distinct(right, target);
    alglib::sparsemergepatterns(left, right, target);
}

bool gather_into(sparsematrix &target, const sparsematrix &source)
{
    require_distinct(source, target);
    return alglib::sparsetrygatherclear(target, source);
}
}

void bind_sparse_matrix(Module raw)
{
    define_class_under<sparsematrix>(raw, "SparseMatrix")
        .define_constructor(Constructor<sparsematrix>())
        .define_method("rows", [](const sparsematrix &matrix) { return alglib::sparsegetnrows(matrix); })
        .define_method("columns", [](const sparsematrix &matrix) { return alglib::sparsegetncols(matrix); })
        .define_method("[]", [](const sparsematrix &matrix, ae_int_t row, ae_int_t column) {
            return alglib::sparseget(matrix, row, column);
        })
        .define_method("[]=", [](sparsematrix &matrix, ae_int_t row, ae_int_t column, double value) {
            alglib::sparseset(matrix, row, column, value);
        });

    const Arg matrix("matrix");
    const Arg rows("rows"), columns("columns"), source("source"), target("target");
    const auto optional_rows = Arg("rows") = Length{};
    const auto optional_columns = Arg("columns") = Length{};
    const auto capacity = Arg("capacity") = Length{};

    raw.define_module_function("sparsecreate", &create_hash, rows, columns, capacity)
       .define_module_function("sparsecreatebuf", &create_hash_buffer, rows, columns, target, capacity)
       .define_module_function("sparsecreatecrs", &create_crs, rows, columns, Arg("counts"))
       .define_module_function("sparsecreatecrsbuf", &create_crs_into<alglib::sparsecreatecrsbuf>,
                               rows, columns, Arg("counts"), target)
       .define_module_function("sparsecreatecrsempty",
                               &create_matrix<alglib::sparsecreatecrsempty, ae_int_t>, columns)
       .define_module_function("sparsecreatecrsemptybuf", with_default_parameters<alglib::sparsecreatecrsemptybuf>(),
                               columns, target)
       .define_module_function("sparsecreatecrsfromdense", &create_from_dense,
                               Arg("input"), optional_rows, optional_columns)
       .define_module_function("sparsecreatecrsfromdensebuf", &create_from_dense_into<alglib::sparsecreatecrsfromdensebuf>,
                               Arg("input"), target, optional_rows, optional_columns)
       .define_module_function("sparsecreatecrsfromdensev", &create_from_flat, Arg("input"), rows, columns)
       .define_module_function("sparsecreatecrsfromdensevbuf", &create_from_flat_into<alglib::sparsecreatecrsfromdensevbuf>,
                               Arg("input"), rows, columns, target)
       .define_module_function("sparsecreatecrsfromcrsrangebuf", &copy_range_into,
                               source, Arg("first"), Arg("last"), target)
       .define_module_function("sparsecreatesks", &create_skyline, rows, columns, Arg("lower"), Arg("upper"))
       .define_module_function("sparsecreatesksbuf", &create_skyline_into<alglib::sparsecreatesksbuf>,
                               rows, columns, Arg("lower"), Arg("upper"), target)
       .define_module_function("sparsecreatesksband", &create_matrix<alglib::sparsecreatesksband, ae_int_t, ae_int_t, ae_int_t>,
                               rows, columns, Arg("bandwidth"))
       .define_module_function("sparsecreatesksbandbuf", with_default_parameters<alglib::sparsecreatesksbandbuf>(),
                               rows, columns, Arg("bandwidth"), target)
       .define_module_function("sparseget", with_default_parameters<alglib::sparseget>(), matrix, Arg("row"), Arg("column"))
       .define_module_function("sparseset", with_default_parameters<alglib::sparseset>(),
                               matrix, Arg("row"), Arg("column"), Arg("value"))
       .define_module_function("sparseadd", with_default_parameters<alglib::sparseadd>(),
                               matrix, Arg("row"), Arg("column"), Arg("value"))
       .define_module_function("sparserewriteexisting", with_default_parameters<alglib::sparserewriteexisting>(),
                               matrix, Arg("row"), Arg("column"), Arg("value"))
       .define_module_function("sparseexists", with_default_parameters<alglib::sparseexists>(),
                               matrix, Arg("row"), Arg("column"))
       .define_module_function("sparsegetdiagonal", &get_diagonal, matrix, Arg("index"))
       .define_module_function("sparsegetrow", &get_row, matrix, Arg("row"))
       .define_module_function("sparsegetcompressedrow", &get_compressed_row, matrix, Arg("row"))
       .define_module_function("sparseenumerate", &enumerate, matrix)
       .define_module_function("sparseappendcompressedrow", &append_compressed_row,
                               matrix, columns, Arg("values"), Arg("nz") = Length{})
       .define_module_function("sparseappendemptyrow", with_default_parameters<alglib::sparseappendemptyrow>(), matrix)
       .define_module_function("sparseappendelement", with_default_parameters<alglib::sparseappendelement>(),
                               matrix, Arg("column"), Arg("value"))
       .define_module_function("sparseappendmatrix", &append_matrix, target, source)
       .define_module_function("sparsegetnrows", with_default_parameters<alglib::sparsegetnrows>(), matrix)
       .define_module_function("sparsegetncols", with_default_parameters<alglib::sparsegetncols>(), matrix)
       .define_module_function("sparsegetmatrixtype", with_default_parameters<alglib::sparsegetmatrixtype>(), matrix)
       .define_module_function("sparsegetlowercount", with_default_parameters<alglib::sparsegetlowercount>(), matrix)
       .define_module_function("sparsegetuppercount", with_default_parameters<alglib::sparsegetuppercount>(), matrix)
       .define_module_function("sparseishash", with_default_parameters<alglib::sparseishash>(), matrix)
       .define_module_function("sparseiscrs", with_default_parameters<alglib::sparseiscrs>(), matrix)
       .define_module_function("sparseissks", with_default_parameters<alglib::sparseissks>(), matrix)
       .define_module_function("sparseconvertto", with_default_parameters<alglib::sparseconvertto>(), matrix, Arg("format"))
       .define_module_function("sparseconverttocrs", with_default_parameters<alglib::sparseconverttocrs>(), matrix)
       .define_module_function("sparseconverttohash", with_default_parameters<alglib::sparseconverttohash>(), matrix)
       .define_module_function("sparseconverttosks", with_default_parameters<alglib::sparseconverttosks>(), matrix)
       .define_module_function("sparsecopy", &create_matrix<alglib::sparsecopy, const sparsematrix &>, source)
       .define_module_function("sparsecopybuf", &copy_into<alglib::sparsecopybuf>, source, target)
       .define_module_function("sparsecopytobuf", &convert_into, source, Arg("format"), target)
       .define_module_function("sparsecopytocrs", &create_matrix<alglib::sparsecopytocrs, const sparsematrix &>, source)
       .define_module_function("sparsecopytocrsbuf", &copy_into<alglib::sparsecopytocrsbuf>, source, target)
       .define_module_function("sparsecopytohash", &create_matrix<alglib::sparsecopytohash, const sparsematrix &>, source)
       .define_module_function("sparsecopytohashbuf", &copy_into<alglib::sparsecopytohashbuf>, source, target)
       .define_module_function("sparsecopytosks", &create_matrix<alglib::sparsecopytosks, const sparsematrix &>, source)
       .define_module_function("sparsecopytosksbuf", &copy_into<alglib::sparsecopytosksbuf>, source, target)
       .define_module_function("sparsecopytransposecrs",
                               &create_matrix<alglib::sparsecopytransposecrs, const sparsematrix &>, source)
       .define_module_function("sparsecopytransposecrsbuf", &copy_into<alglib::sparsecopytransposecrsbuf>, source, target)
       .define_module_function("sparsecopytransposecrsxbuf", &copy_transposed_triangle_into, source, Arg("triangle"), target)
       .define_module_function("sparsetransposecrs", with_default_parameters<alglib::sparsetransposecrs>(), matrix)
       .define_module_function("sparsetransposesks", with_default_parameters<alglib::sparsetransposesks>(), matrix)
       .define_module_function("sparsesymmpermtbl", &permute<alglib::sparsesymmpermtbl>,
                               source, Arg("upper"), Arg("permutation"))
       .define_module_function("sparsesymmpermtbltranspose", &permute<alglib::sparsesymmpermtbltranspose>,
                               source, Arg("upper"), Arg("permutation"))
       .define_module_function("sparsesymmpermtblbuf", &permute_into<alglib::sparsesymmpermtblbuf>,
                               source, Arg("upper"), Arg("permutation"), target)
       .define_module_function("sparsesymmpermtbltransposebuf", &permute_into<alglib::sparsesymmpermtbltransposebuf>,
                               source, Arg("upper"), Arg("permutation"), target)
       .define_module_function("sparseswap", with_default_parameters<alglib::sparseswap>(), Arg("left"), Arg("right"))
       .define_module_function("sparseresizematrix", with_default_parameters<alglib::sparseresizematrix>(), matrix)
       .define_module_function("sparsefree", with_default_parameters<alglib::sparsefree>(), matrix)
       .define_module_function("sparsetrygatherclear", &gather_into, target, source)
       .define_module_function("sparsemergepatterns", &merge_patterns, Arg("left"), Arg("right"), target);
}
}
