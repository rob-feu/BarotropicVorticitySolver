#pragma once

#include <cstddef>

#include "BarotropicVorticitySolver/FiniteDifference/field.h"
#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

enum Diff {
    CTRL, // Central difference
    FWD, // Forward difference
    BWD // Backward difference
};

// ------ Field derivatives ------

// Local first order derivative along x --------
inline double d_dx_at(Grid& g, Field& f, size_t i, size_t j, double inv, Diff diff_mode) {
    switch (diff_mode) {
        case Diff::CTRL:
            return (g.get(f, i+1, j) - g.get(f, i-1, j)) * inv;
        case Diff::FWD:
            return (g.get(f, i+1, j) - g.get(f, i, j)) * inv;
        case Diff::BWD:
            return (g.get(f, i, j) - g.get(f, i-1, j)) * inv;
    }
}

// Central
inline double d_dx_ctrl_at(Grid& g, Field& f, size_t i, size_t j, double inv2dx) {
    return (g.get(f, i+1, j) - g.get(f, i-1, j)) * inv2dx;
}

// Forward
inline double d_dx_fwd_at(Grid& g, Field& f, size_t i, size_t j, double invdx) {
    return (g.get(f, i+1, j) - g.get(f, i, j)) * invdx;
}

// Backward
inline double d_dx_bwd_at(Grid& g, Field& f, size_t i, size_t j, double invdx) {
    return (g.get(f, i, j) - g.get(f, i-1, j)) * invdx;
}

// Local first order derivative along y --------
inline double d_dy_at(Grid& g, Field& f, size_t i, size_t j, double inv, Diff diff_mode) {
    switch (diff_mode) {
        case Diff::CTRL:
            return (g.get(f, i, j+1) - g.get(f, i, j-1)) * inv;
        case Diff::FWD:
            return (g.get(f, i, j+1) - g.get(f, i, j)) * inv;
        case Diff::BWD:
            return (g.get(f, i, j) - g.get(f, i, j-1)) * inv;
    }
}

// Central
inline double d_dy_ctrl_at(Grid& g, Field& f, size_t i, size_t j, double inv2dy) {
    return (g.get(f, i, j+1) - g.get(f, i, j-1)) * inv2dy;
}

// Forward
inline double d_dy_fwd_at(Grid& g, Field& f, size_t i, size_t j, double invdy) {
    return (g.get(f, i, j+1) - g.get(f, i, j)) * invdy;
}

// Backward
inline double d_dy_bwd_at(Grid& g, Field& f, size_t i, size_t j, double invdy) {
    return (g.get(f, i, j) - g.get(f, i, j-1)) * invdy;
}

// Local second order derivative along x --------
inline double d2_dx2_at(Grid& g, Field& f, size_t i, size_t j, double invdx2) {
    return (g.get(f, i+1, j) + g.get(f, i-1, j) - 2*g.get(f, i, j)) * invdx2;
}

// Local second order derivative along y --------
inline double d2_dy2_at(Grid& g, Field& f, size_t i, size_t j, double invdy2) {
    return (g.get(f, i, j+1) + g.get(f, i, j-1) - 2*g.get(f, i, j)) * invdy2;
}

// Local 3-point Laplacian operator --------
inline double laplacian_at(Grid& g, Field& f, size_t i, size_t j, double invdx2, double invdy2) {
    return d2_dx2_at(g, f, i, j, invdx2) + d2_dy2_at(g, f, i, j, invdy2);
}

// Global first order derivative along x
inline Field d_dx_ctrl(Grid& g, Field& f, double inv2dx) {
    Field out = Field(g.size(), 0.0, "ddx_"+f.getName(), f.getOffset());

    for (int j = 1; j < g.get_ny() - 1; ++j) {
        for (int i = 1; i < g.get_nx() - 1; ++i) {
            out.set(d_dx_ctrl_at(g, f, i, j, inv2dx), j * g.get_nx() + i);
        }
    }
    return out;
}

// Global first order derivative along y
inline Field d_dy_ctrl(Grid& g, Field& f, double inv2dy) {
    Field out = Field(g.size(), 0.0, "ddy_"+f.getName(), f.getOffset());

    for (int j = 1; j < g.get_ny() - 1; ++j) {
        for (int i = 1; i < g.get_nx() - 1; ++i) {
            out.set(d_dy_ctrl_at(g, f, i, j, inv2dy), j * g.get_nx() + i);
        }
    }
    return out;
}

// ------ Average operators ------

// Four-point average (up-left)
inline double average_upleft_at(Grid& g, Field& f, size_t i, size_t j) {
    return 0.25 * (g.get(f, i-1, j) + g.get(f, i, j) + g.get(f, i-1, j+1) + g.get(f, i, j+1));
}

// Four-point average (down-right)
inline double average_downright_at(Grid& g, Field& f, size_t i, size_t j) {
    return 0.25 * (g.get(f, i, j) + g.get(f, i+1, j) + g.get(f, i, j-1) + g.get(f, i+1, j-1));
}

// Two-point horizontal average
inline double average_hor_at(Grid& g, Field& f, size_t i, size_t j) {
    return 0.5 * (g.get(f, i-1, j) + g.get(f, i, j));
}

//Two-point vertical average
inline double average_vert_at(Grid& g, Field& f, size_t i, size_t j) {
    return 0.5 * (g.get(f, i, j-1) + g.get(f, i, j));
}