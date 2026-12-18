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

void FiniteDifferenceSolver::computeF() {
    const double inv2dx = 1 / (2 * state_.get_dx());
    const double inv2dy = 1 / (2 * state_.get_dy());

    for (int j = 0; j < state_.get_ny(); ++j) {
        for (int i = 0; i < state_.get_nx(); ++i) {
            double duzetadx = (state_.u(i+1, j)*state_.zeta(i+1, j) - state_.u(i-1, j)*state_.zeta(i-1, j)) * inv2dx;
            double duzetady = (state_.u(i, j+1)*state_.zeta(i, j+1) - state_.u(i, j-1)*state_.zeta(i, j-1)) * inv2dy;

            state_.F(i, j) = duzetadx + duzetady + beta_*state_.v(i, j);
        }
    }
}

void FiniteDifferenceSolver::computeSpeedAndZeta() {
    const double inv2dx = 1 / (2 * state_.get_dx());
    const double inv2dy = 1 / (2 * state_.get_dy());
    const double invdx2 = 1 / (state_.get_dx() * state_.get_dx());
    const double invdy2 = 1 / (state_.get_dy() * state_.get_dy());

    for (int j = 0; j < state_.get_ny(); ++j) {
        for (int i = 0; i < state_.get_nx(); ++i) {
            computeLocalSpeed(i, j, inv2dx, inv2dy);
            computeLocalZeta(i, j, invdx2, invdy2);
        }
    }
}

/**
 * Compute the horizontal speed components with the streamfunction.
 */
void FiniteDifferenceSolver::computeLocalSpeed(size_t i, size_t j, const double& inv2dx, const double& inv2dy) {
    state_.u(i, j) = (state_.psi(i, j-1) - state_.psi(i, j+1)) * inv2dy;
    state_.v(i, j) = (state_.psi(i+1, j) - state_.psi(i-1, j)) * inv2dx;
}

/**
 * Compute the vorticity from the Laplacian of the streamfunction.
 */
void FiniteDifferenceSolver::computeLocalZeta(size_t i, size_t j, const double& invdx2, const double& invdy2) {
    state_.zeta(i, j) = (state_.psi(i+1, j) + state_.psi(i-1, j) - 2*state_.psi(i, j)) * invdx2 + 
                        (state_.psi(i, j-1) + state_.psi(i, j-1) - 2*state_.psi(i, j)) * invdy2;
}