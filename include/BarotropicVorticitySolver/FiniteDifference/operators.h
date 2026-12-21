#pragma once

#include <cstddef>

#include "BarotropicVorticitySolver/FiniteDifference/field.h"
#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

inline double d_dx_at(Grid& g, Field& f, size_t i, size_t j, double inv2dx) {
    return (g.get(f, i+1, j) - g.get(f, i-1, j)) * inv2dx;
}

inline double d_dy_at(Grid& g, Field& f, size_t i, size_t j, double inv2dy) {
    return (g.get(f, i, j+1) - g.get(f, i, j-1)) * inv2dy;
}

inline double d2_dx2_at(Grid& g, Field& f, size_t i, size_t j, double invdx2) {
    return (g.get(f, i+1, j) + g.get(f, i-1, j) - 2*g.get(f, i, j)) * invdx2;
}

inline double d2_dy2_at(Grid& g, Field& f, size_t i, size_t j, double invdy2) {
    return (g.get(f, i, j+1) + g.get(f, i, j-1) - 2*g.get(f, i, j)) * invdy2;
}

inline double laplacian_at(Grid& g, Field& f, size_t i, size_t j, double invdx2, double invdy2) {
    return d2_dx2_at(g, f, i, j, invdx2) + d2_dy2_at(g, f, i, j, invdy2);
}