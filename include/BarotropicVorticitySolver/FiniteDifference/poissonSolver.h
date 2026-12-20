#pragma once

#include <cstddef>
#include <vector>
#include <Eigen/Sparse>

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

/**
 * Solve the Poisson equation on a 2D grid as a linear set of equations from the finite difference scheme.
 * 
 * The linear set of equations can be put under the form of: Ax = b
 * With A the weight coupling matrix, x the unknown vector and b a know source vector.
 * 
 * The main step of the solver are:
 * * Assemble the A matrix. This is done at the initialization of the object.
 * * Solve the linear system with a dedicated method which take the b vector as an argument.
 * 
 * A is a sparse matrix 
 */
class PoissonSolver {
    private:
        Eigen::SparseMatrix<double> A_;

    public:
        PoissonSolver(size_t nx, size_t ny, double& dx, double& dy, bool useGhostCells = true);

        void assembleMatrix();

};