#include <rice/rice.hpp>
#include <rice/stl.hpp>
#include "alglibmisc.h"
#include "alglib_converters.h"
#include "alglib_utils.h"

double rb_hqrndnormal();
Array rb_hqrndnormalv(alglib::ae_int_t n);
void init_alglib_random(Module raw);
