#include "bindings.hpp"
#include "data_analysis/neural_network_trainer.hpp"
#include <algorithm>

namespace ruby_alglib::neural_network
{
alglib::mlpreport training_report()
{
    alglib::mlpreport report;
    *report.c_ptr() = {};
    return report;
}

alglib::mlpcvreport validation_report()
{
    alglib::mlpcvreport report;
    *report.c_ptr() = {};
    return report;
}
}

namespace ruby_alglib
{
using namespace Rice;

namespace
{
using namespace neural_network;
using alglib::mlpcvreport;
using alglib::mlpreport;
using alglib::sparsematrix;

template <auto constructor>
Trainer create(ae_int_t inputs, ae_int_t outputs)
{
    if (inputs < 1 || outputs < 1 || inputs > element_limit - outputs)
    {
        throw std::invalid_argument("invalid neural network trainer dimensions");
    }
    Trainer trainer;
    constructor(inputs, outputs, trainer.native, alglib::xdefault);
    return trainer;
}

Shape shape_of(const Trainer &trainer)
{
    const auto &state = *trainer.native.c_ptr();
    return {state.nin, state.nout, !state.rcpar};
}

void set_dataset(Trainer &trainer, Array samples, Length count)
{
    const auto n = count.value_or(samples.size());
    const auto data = checked_samples(shape_of(trainer), samples, n);
    alglib::mlpsetdataset(trainer.native, data, n);
    trainer.step = Trainer::Step::idle;
}

void set_sparse_dataset(Trainer &trainer, const sparsematrix &samples, Length count)
{
    const auto n = count.value_or(alglib::sparsegetnrows(samples));
    check_sparse(shape_of(trainer), samples, n);
    alglib::mlpsetsparsedataset(trainer.native, samples, n);
    trainer.step = Trainer::Step::idle;
}

template <auto function, typename... Arguments>
void configure(Trainer &trainer, Arguments... values)
{
    function(trainer.native, values..., alglib::xdefault);
    trainer.step = Trainer::Step::idle;
}

mlpreport train(Trainer &trainer, multilayerperceptron &network, ae_int_t restarts)
{
    auto report = training_report();
    trainer.step = Trainer::Step::idle;
    alglib::mlptrainnetwork(trainer.native, network, restarts, report);
    return report;
}

mlpreport cross_validate(Trainer &trainer, const multilayerperceptron &network, ae_int_t folds, ae_int_t restarts)
{
    auto report = training_report();
    alglib::mlpkfoldcv(trainer.native, network, restarts, folds, report);
    return report;
}

void start(Trainer &trainer, multilayerperceptron &network, bool random_start)
{
    trainer.step = Trainer::Step::idle;
    alglib::mlpstarttraining(trainer.native, network, random_start);
    trainer.step = Trainer::Step::active;
}

bool advance(Trainer &trainer, multilayerperceptron &network)
{
    if (trainer.step == Trainer::Step::finished)
    {
        return false;
    }
    if (trainer.step != Trainer::Step::active)
    {
        throw std::runtime_error("start neural network training before stepping");
    }
    const auto &active = trainer.native.c_ptr()->session.network.structinfo;
    const auto &target = network.c_ptr()->structinfo;
    if (active.cnt != target.cnt ||
        !std::equal(active.ptr.p_int, active.ptr.p_int + active.cnt, target.ptr.p_int))
    {
        throw std::invalid_argument("neural network geometry differs from the active training session");
    }
    if (alglib::mlpcontinuetraining(trainer.native, network))
    {
        return true;
    }
    trainer.step = Trainer::Step::finished;
    return false;
}
}

void bind_neural_network_trainer(Module raw)
{
    define_class_under<Trainer>(raw, "MLPTrainer");
    define_class_under<mlpreport>(raw, "MLPReport")
        .define_method("relclserror", [](const mlpreport &report) { return report.relclserror; })
        .define_method("avgce", [](const mlpreport &report) { return report.avgce; })
        .define_method("rmserror", [](const mlpreport &report) { return report.rmserror; })
        .define_method("avgerror", [](const mlpreport &report) { return report.avgerror; })
        .define_method("avgrelerror", [](const mlpreport &report) { return report.avgrelerror; })
        .define_method("ngrad", [](const mlpreport &report) { return report.ngrad; })
        .define_method("nhess", [](const mlpreport &report) { return report.nhess; })
        .define_method("ncholesky", [](const mlpreport &report) { return report.ncholesky; });
    define_class_under<mlpcvreport>(raw, "MLPCVReport")
        .define_method("relclserror", [](const mlpcvreport &report) { return report.relclserror; })
        .define_method("avgce", [](const mlpcvreport &report) { return report.avgce; })
        .define_method("rmserror", [](const mlpcvreport &report) { return report.rmserror; })
        .define_method("avgerror", [](const mlpcvreport &report) { return report.avgerror; })
        .define_method("avgrelerror", [](const mlpcvreport &report) { return report.avgrelerror; });

    const Arg inputs("inputs"), outputs("outputs"), trainer("trainer"), network("network"), samples("samples");
    const auto n = Arg("n") = Length{};
    const auto restarts = Arg("restarts") = ae_int_t{0};
    raw.define_module_function("mlpcreatetrainer", &create<alglib::mlpcreatetrainer>, inputs, outputs)
       .define_module_function("mlpcreatetrainercls", &create<alglib::mlpcreatetrainercls>, inputs, Arg("classes"))
       .define_module_function("mlpsetdataset", &set_dataset, trainer, samples, n)
       .define_module_function("mlpsetsparsedataset", &set_sparse_dataset, trainer, samples, n)
       .define_module_function("mlpsetdecay", &configure<alglib::mlpsetdecay, double>, trainer, Arg("decay"))
       .define_module_function("mlpsetcond", &configure<alglib::mlpsetcond, double, ae_int_t>,
                               trainer, Arg("weight_step"), Arg("max_iterations"))
       .define_module_function("mlpsetalgobatch", &configure<alglib::mlpsetalgobatch>, trainer)
       .define_module_function("mlptrainnetwork", &train, trainer, network, restarts)
       .define_module_function("mlpkfoldcv", &cross_validate, trainer, network, Arg("folds"), restarts)
       .define_module_function("mlpstarttraining", &start, trainer, network, Arg("random_start") = true)
       .define_module_function("mlpcontinuetraining", &advance, trainer, network);
}
}
