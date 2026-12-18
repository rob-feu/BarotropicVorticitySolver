#pragma once

#include <cstddef>
#include <vector>
#include <cmath>

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

class FiniteDifferenceSolver {
    private:
        Grid state_; // Current physical state
        Grid nextState_; // Next physical state after time stepping
        const double beta_; // Beta parameter

    public:
        FiniteDifferenceSolver(Grid& state, double beta) 
                                : state_(state), nextState_(state), beta_(beta) {}

        Grid& getState();

        void initPsi(const double& coriolisParam, 
                     const double& latitude, 
                     const std::vector<double>& geopotential);

        void computeF();

        void computeSpeedAndZeta();

        void computeLocalSpeed(size_t i, size_t j, const double& inv2dx, const double& inv2dy);

        void computeLocalZeta(size_t i, size_t j, const double& invdx2, const double& invdy2);
};