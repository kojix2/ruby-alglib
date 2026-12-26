#pragma once

#include "optimization/programs/mathematical_program.hpp"

namespace ruby_alglib
{
using QuadraticProgram = mathematical_program::Program<alglib::minqpstate>;
}
