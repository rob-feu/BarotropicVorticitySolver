#include "BarotropicVorticitySolver/FiniteDifference/finiteDifferenceSolver.h"

Grid& FiniteDifferenceSolver::getState() {return state_;}

void FiniteDifferenceSolver::initPsi(const double& coriolisParam, 
                                     const double& latitude, 
                                     const std::vector<double>& geopotential) {
    const double pi = 3.14159;
    double f0 = 2*coriolisParam*std::sin(latitude*pi/180);
    
    std::vector<double> psi;
    for (const double& g : geopotential) {
        psi.push_back(g/f0);
    }
    state_.setPsi(psi);
}

void computeF(Grid& grid) {
    
}

/**
 * Compute the horizontal speed components with the streamfunction.
 */
void FiniteDifferenceSolver::computeSpeed() {
    double d = state_.get_d();

    for (int j = 0; j < state_.get_ny(); ++j) {
        for (int i = 0; i < state_.get_nx(); ++i) {
            state_.u(i, j) = (state_.psi(i, j-1) - state_.psi(i, j+1))/(2*d);
            state_.v(i, j) = (state_.psi(i+1, j) - state_.psi(i-1, j))/(2*d);
        }
    }
}



/**
 * Compute the vorticity from the Laplacian of the streamfunction.
 */
void FiniteDifferenceSolver::computeZeta() {
    double d = state_.get_d();

    for (int j = 0; j < state_.get_ny(); ++j) {
        for (int i = 0; i < state_.get_nx(); ++i) {
            state_.zeta(i, j) = (state_.psi(i+1, j) + state_.psi(i-1, j) + 
                               state_.psi(i, j-1) + state_.psi(i, j-1) - 
                               4*state_.psi(i, j))/(d*d);
        }
    }
}