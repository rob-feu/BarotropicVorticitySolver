#pragma once

#include <cstddef>
#include <vector>
#include <cmath>

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"
#include "BarotropicVorticitySolver/FiniteDifference/poissonSolver.h"
#include "BarotropicVorticitySolver/FiniteDifference/operators.h"

class FiniteDifferenceSolver {
    private:
        Grid state_; // Current physical state
        Grid prevState_; // Previous physical state
        Grid nextState_; // Next physical state after time stepping

        const double beta_; // Beta parameter
        const double dt_; // Time step
        const int Nt_; // Number of time step
        int t_ = 0; // Current time step

        PoissonSolver poissonSolver = PoissonSolver(state_.get_nx(), state_.get_ny(),
                                                    state_.get_dx(), state_.get_dy()); // Poisson equation solver for the streamfunction

    public:
        FiniteDifferenceSolver(Grid& state, const double& beta, const double& dt, const int& Nt) 
                                : state_(state), prevState_(state), nextState_(state), beta_(beta), dt_(dt), Nt_(Nt) {
            poissonSolver.assembleMatrix();
            poissonSolver.factorizeMatrix();
        }

        Grid& getState();

        Grid& getPrevState();

        Grid& getNextState();

        void initialization(const double& coriolisParam, 
                            const double& latitude, 
                            const std::vector<double>& geopotential);

        void solveVort(int timeStepper);

        static Field computeF(Grid& state, double beta);

        void computeSpeed();

        static void computeSpeed(Grid& state);

        void computeSpeedAndZeta(); // Used for initialization

        static std::vector<Field> halfShift_interpolation(Grid& state);

        void computeLocalSpeedComponents_ctrl(size_t i, size_t j, 
                                              const double& inv2dx, const double& inv2dy);
                                
        void computeLocalSpeedComponents_bwd(size_t i, size_t j, 
                                             const double& invdx, const double& invdy);

        static void computeLocalSpeedComponents_ctrl(Grid& state, size_t i, size_t j, 
                                                     const double& inv2dx, const double& inv2dy);
                                
        static void computeLocalSpeedComponents_bwd(Grid& state, size_t i, size_t j, 
                                                    const double& invdx, const double& invdy);

        void computeLocalZeta(size_t i, size_t j, const double& invdx2, const double& invdy2);

        void step();
};