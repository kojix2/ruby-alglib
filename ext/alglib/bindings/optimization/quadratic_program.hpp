#pragma once

#include "optimization/mathematical_program.hpp"

namespace ruby_alglib
{
using QuadraticProgram = mathematical_program::Program<alglib::minqpstate>;
}
