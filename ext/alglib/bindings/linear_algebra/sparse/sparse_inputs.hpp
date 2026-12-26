#pragma once

#include "linalg.h"

namespace ruby_alglib
{
// Several operations read diagonal offsets or column indices before checking
// that a CRS matrix's promised entries have been populated. SparseGet checks
// that condition before looking up the entry.
inline void require_initialized_crs(const alglib::sparsematrix &matrix)
{
    if (alglib::sparseiscrs(matrix) && alglib::sparsegetnrows(matrix) > 0)
    {
        static_cast<void>(alglib::sparseget(matrix, 0, 0));
    }
}
}
