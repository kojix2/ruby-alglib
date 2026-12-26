#include "bindings.hpp"
#include "optimization.h"
#include "support/arrays.hpp"

namespace ruby_alglib
{
using namespace Rice;

namespace
{
template <typename Report>
auto define_line_report(Module raw, const char *name)
{
    return define_class_under<Report>(raw, name)
        .define_method("positive", [](const Report &report) { return bool(report.positive); })
        .define_method("fidx", [](const Report &report) { return report.fidx; })
        .define_method("x0", [](const Report &report) { return to_ruby(report.x0); })
        .define_method("d", [](const Report &report) { return to_ruby(report.d); })
        .define_method("n", [](const Report &report) { return report.n; })
        .define_method("stp", [](const Report &report) { return to_ruby(report.stp); })
        .define_method("cnt", [](const Report &report) { return report.cnt; })
        .define_method("stpidxa", [](const Report &report) { return report.stpidxa; })
        .define_method("stpidxb", [](const Report &report) { return report.stpidxb; })
        .define_method("inneriter", [](const Report &report) { return report.inneriter; })
        .define_method("outeriter", [](const Report &report) { return report.outeriter; });
}
}

void bind_optimization_guard(Module raw)
{
    using Report = alglib::optguardreport;
    define_class_under<Report>(raw, "OptGuardReport")
        .define_method("nonc0suspected", [](const Report &r) { return bool(r.nonc0suspected); })
        .define_method("nonc0test0positive", [](const Report &r) { return bool(r.nonc0test0positive); })
        .define_method("nonc0fidx", [](const Report &r) { return r.nonc0fidx; })
        .define_method("nonc0lipschitzc", [](const Report &r) { return r.nonc0lipschitzc; })
        .define_method("nonc1suspected", [](const Report &r) { return bool(r.nonc1suspected); })
        .define_method("nonc1test0positive", [](const Report &r) { return bool(r.nonc1test0positive); })
        .define_method("nonc1test1positive", [](const Report &r) { return bool(r.nonc1test1positive); })
        .define_method("nonc1fidx", [](const Report &r) { return r.nonc1fidx; })
        .define_method("nonc1lipschitzc", [](const Report &r) { return r.nonc1lipschitzc; })
        .define_method("badgradsuspected", [](const Report &r) { return bool(r.badgradsuspected); })
        .define_method("badgradfidx", [](const Report &r) { return r.badgradfidx; })
        .define_method("badgradvidx", [](const Report &r) { return r.badgradvidx; })
        .define_method("badgradxbase", [](const Report &r) { return to_ruby(r.badgradxbase); })
        .define_method("badgraduser", [](const Report &r) { return to_ruby(r.badgraduser); })
        .define_method("badgradnum", [](const Report &r) { return to_ruby(r.badgradnum); });

    using NonC0 = alglib::optguardnonc0report;
    using NonC1Test0 = alglib::optguardnonc1test0report;
    using NonC1Test1 = alglib::optguardnonc1test1report;
    define_line_report<NonC0>(raw, "OptGuardNonC0Report")
        .define_method("f", [](const NonC0 &report) { return to_ruby(report.f); });
    define_line_report<NonC1Test0>(raw, "OptGuardNonC1Test0Report")
        .define_method("f", [](const NonC1Test0 &report) { return to_ruby(report.f); });
    define_line_report<NonC1Test1>(raw, "OptGuardNonC1Test1Report")
        .define_method("vidx", [](const NonC1Test1 &report) { return report.vidx; })
        .define_method("g", [](const NonC1Test1 &report) { return to_ruby(report.g); });
}
}
