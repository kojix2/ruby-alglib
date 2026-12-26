#pragma once

#include "data_analysis/neural_network/neural_network.hpp"

namespace ruby_alglib::neural_network
{
struct Trainer
{
    enum class Step { idle, active, finished };

    alglib::mlptrainer native;
    Step step = Step::idle;
};

alglib::mlpreport training_report();
alglib::mlpcvreport validation_report();
}
