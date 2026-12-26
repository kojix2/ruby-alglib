#include "bindings.hpp"
#include "support/arrays.hpp"
#include "integration.h"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using alglib::ae_int_t;
using alglib::real_1d_array;

template <auto function, bool kronrod, typename... Args>
Array quadrature(Args... args)
{
    ae_int_t info = 0;
    real_1d_array nodes;
    real_1d_array weights;
    real_1d_array gauss_weights;
    if constexpr (kronrod)
    {
        function(args..., info, nodes, weights, gauss_weights, alglib::xdefault);
    }
    else
    {
        function(args..., info, nodes, weights, alglib::xdefault);
    }
    Array result;
    result.push(info);
    result.push(to_ruby(nodes));
    result.push(to_ruby(weights));
    if constexpr (kronrod)
    {
        result.push(to_ruby(gauss_weights));
    }
    return result;
}

Array gauss_recurrence(Array alpha, Array beta, double mu0, ae_int_t n)
{
    const ae_int_t length = n > 0 ? n : 0;
    auto a = real_vector(alpha, length);
    auto b = real_vector(beta, length);
    return quadrature<alglib::gqgeneraterec, false>(a, b, mu0, n);
}

Array gauss_lobatto(Array alpha, Array beta, double mu0, double left, double right, ae_int_t n)
{
    const ae_int_t length = n >= 3 ? n - 1 : 0;
    auto a = real_vector(alpha, length);
    auto b = real_vector(beta, length);
    return quadrature<alglib::gqgenerategausslobattorec, false>(a, b, mu0, left, right, n);
}

Array gauss_radau(Array alpha, Array beta, double mu0, double left, ae_int_t n)
{
    const ae_int_t length = n >= 2 ? n : 0;
    auto a = real_vector(alpha, length > 0 ? length - 1 : 0);
    auto b = real_vector(beta, length);
    return quadrature<alglib::gqgenerategaussradaurec, false>(a, b, mu0, left, n);
}

Array kronrod_recurrence(Array alpha, Array beta, double mu0, ae_int_t n)
{
    const bool valid_order = n >= 3 && n % 2 != 0;
    const ae_int_t k = n / 2;
    auto a = real_vector(alpha, valid_order ? k + k / 2 + 1 : 0);
    auto b = real_vector(beta, valid_order ? k + (k + 1) / 2 + 1 : 0);
    // The reference leaves beta[0] unused. ALGLIB checks it before replacing it with mu0.
    if (valid_order)
    {
        b[0] = mu0;
    }
    return quadrature<alglib::gkqgeneraterec, true>(a, b, mu0, n);
}

Array kronrod_legendre_table(ae_int_t n)
{
    real_1d_array nodes;
    real_1d_array kronrod_weights;
    real_1d_array gauss_weights;
    double epsilon = 0.0;
    alglib::gkqlegendretbl(n, nodes, kronrod_weights, gauss_weights, epsilon);
    Array result;
    result.push(to_ruby(nodes));
    result.push(to_ruby(kronrod_weights));
    result.push(to_ruby(gauss_weights));
    result.push(epsilon);
    return result;
}

}

void bind_gauss_quadrature(Module raw)
{
    raw.define_module_function("gqgeneraterec", &gauss_recurrence)
       .define_module_function("gqgenerategausslobattorec", &gauss_lobatto)
       .define_module_function("gqgenerategaussradaurec", &gauss_radau)
       .define_module_function("gqgenerategausslegendre", &quadrature<alglib::gqgenerategausslegendre, false, ae_int_t>)
       .define_module_function("gqgenerategaussjacobi",
                               &quadrature<alglib::gqgenerategaussjacobi, false, ae_int_t, double, double>)
       .define_module_function("gqgenerategausslaguerre",
                               &quadrature<alglib::gqgenerategausslaguerre, false, ae_int_t, double>)
       .define_module_function("gqgenerategausshermite", &quadrature<alglib::gqgenerategausshermite, false, ae_int_t>)
       .define_module_function("gkqgeneraterec", &kronrod_recurrence)
       .define_module_function("gkqgenerategausslegendre", &quadrature<alglib::gkqgenerategausslegendre, true, ae_int_t>)
       .define_module_function("gkqgenerategaussjacobi",
                               &quadrature<alglib::gkqgenerategaussjacobi, true, ae_int_t, double, double>)
       .define_module_function("gkqlegendrecalc", &quadrature<alglib::gkqlegendrecalc, true, ae_int_t>)
       .define_module_function("gkqlegendretbl", &kronrod_legendre_table);
}

}
