#include "bindings.hpp"
#include "support/array_input.hpp"
#include "statistics.h"
#include <cmath>
#include <optional>

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using Length = std::optional<ae_int_t>;

// Helper function to generic statistical tests
template <typename Func, typename... Args>
Hash perform_test(Func test, const Args &...args)
{
    double bothtails, lefttail, righttail;
    test(args..., bothtails, lefttail, righttail, alglib::xdefault);
    if (!std::isfinite(bothtails) || !std::isfinite(lefttail) || !std::isfinite(righttail))
    {
        throw Rice::Exception(rb_eFloatDomainError, "hypothesis test produced a nonfinite p-value");
    }
    Hash result;
    result["bothtails"] = bothtails;
    result["lefttail"] = lefttail;
    result["righttail"] = righttail;
    return result;
}

Hash pearson_significance(double r, alglib::ae_int_t n)
{
    return perform_test(alglib::pearsoncorrelationsignificance, r, n);
}

Hash spearman_significance(double r, alglib::ae_int_t n)
{
    return perform_test(alglib::spearmanrankcorrelationsignificance, r, n);
}

template <auto function>
Hash one_sample_test(Object values, double null_value, Length n)
{
    const auto input = input_vector(values, n);
    const ae_int_t size = input.length();
    return perform_test(function, input, size, null_value);
}

template <auto function>
Hash two_sample_test(Object x, Object y, Length n, Length m)
{
    const auto a = input_vector(x, n);
    const auto b = input_vector(y, m);
    return perform_test(function, a, a.length(), b, b.length());
}

double jarque_bera(Object values, Length n)
{
    const auto input = input_vector(values, n);
    const ae_int_t size = input.length();
    double p = 0;
    alglib::jarqueberatest(input, size, p);
    if (!std::isfinite(p))
    {
        throw Rice::Exception(rb_eFloatDomainError, "Jarque-Bera test produced a nonfinite p-value");
    }
    return p;
}
}

void bind_hypothesis_testing(Module raw)
{
    const auto n = Arg("n") = Length{};
    const auto m = Arg("m") = Length{};
    raw.define_module_function("jarqueberatest", &jarque_bera, Arg("values"), n)
       .define_module_function("pearsoncorrelationsignificance", &pearson_significance)
       .define_module_function("spearmanrankcorrelationsignificance", &spearman_significance)
       .define_module_function("onesamplevariancetest", &one_sample_test<alglib::onesamplevariancetest>,
                               Arg("values"), Arg("variance"), n)
       .define_module_function("onesamplesigntest", &one_sample_test<alglib::onesamplesigntest>,
                               Arg("values"), Arg("median"), n)
       .define_module_function("wilcoxonsignedranktest", &one_sample_test<alglib::wilcoxonsignedranktest>,
                               Arg("values"), Arg("median"), n)
       .define_module_function("studentttest1", &one_sample_test<alglib::studentttest1>, Arg("values"), Arg("mean"), n)
       .define_module_function("studentttest2", &two_sample_test<alglib::studentttest2>, Arg("x"), Arg("y"), n, m)
       .define_module_function("unequalvariancettest", &two_sample_test<alglib::unequalvariancettest>,
                               Arg("x"), Arg("y"), n, m)
       .define_module_function("ftest", &two_sample_test<alglib::ftest>, Arg("x"), Arg("y"), n, m)
       .define_module_function("mannwhitneyutest", &two_sample_test<alglib::mannwhitneyutest>, Arg("x"), Arg("y"), n, m);
}

}
