#pragma once

#include <cstddef>
#include <vector>
#include <cmath>

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

class FiniteDifferenceSolver {
    private:
        Grid state_;
        Grid nextState_;

    public:
        FiniteDifferenceSolver(Grid& state) 
                                : state_(state), nextState_(state) {}

        Grid& getState();

        void initPsi(const double& coriolisParam, 
                     const double& latitude, 
                     const std::vector<double>& geopotential);

        void computeF();

        std::vector<double> generateGeopotential(const size_t nx, 
                                                 const size_t ny, 
                                                 const double dx, 
                                                 const double dy);

        void computeSpeed();

        void computeZeta();
};