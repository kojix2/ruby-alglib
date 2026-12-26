#pragma once

#include "dataanalysis.h"
#include "support/arrays.hpp"
#include <memory>

namespace ruby_alglib
{
struct DecisionForest
{
    std::shared_ptr<alglib::decisionforest> native = std::make_shared<alglib::decisionforest>();
};

std::string serialize_decision_forest(const DecisionForest &model);
DecisionForest unserialize_decision_forest(const std::string &text);

bool valid_forest_labels(const alglib::real_2d_array &data, alglib::ae_int_t features, alglib::ae_int_t classes);
}
