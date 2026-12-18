#include "BarotropicVorticitySolver/FiniteDifference/finiteDifferenceSolver.h"

Grid& FiniteDifferenceSolver::getState() {return state_;}

Grid& FiniteDifferenceSolver::getPrevState() {return prevState_;}

Grid& FiniteDifferenceSolver::getNextState() {return nextState_;}

void FiniteDifferenceSolver::initialization(const double& coriolisParam, 
                                     const double& latitude, 
                                     const std::vector<double>& geopotential) {
    const double pi = 3.14159;
    double f0 = 2*coriolisParam*std::sin(latitude*pi/180);
    
    std::vector<double> psi;
    for (const double& g : geopotential) {
        psi.push_back(g/f0);
    }
    state_.setPsi(psi);
    computeSpeedAndZeta();
}

void FiniteDifferenceSolver::solveVort() {
    const double inv2dx = 1 / (2 * state_.get_dx());
    const double inv2dy = 1 / (2 * state_.get_dy());

    for (int j = 1; j < state_.get_ny() - 1; ++j) {
        for (int i = 1; i < state_.get_nx() - 1; ++i) {
            double duzetadx = (state_.u(i+1, j)*state_.zeta(i+1, j) - state_.u(i-1, j)*state_.zeta(i-1, j)) * inv2dx;
            double duzetady = (state_.u(i, j+1)*state_.zeta(i, j+1) - state_.u(i, j-1)*state_.zeta(i, j-1)) * inv2dy;

            state_.F(i, j) = duzetadx + duzetady + beta_*state_.v(i, j);

            if (t_ == 0) { // Forward euler for the first time step
                nextState_.zeta(i, j) = state_.zeta(i, j) + dt_ * state_.F(i, j);
            } else { // Central difference
                nextState_.zeta(i, j) = prevState_.zeta(i, j) + 2 * dt_ * state_.F(i, j);
            }
        }
    }
}

void FiniteDifferenceSolver::solveStream() {

}

void FiniteDifferenceSolver::computeSpeed() {
    const double inv2dx = 1 / (2 * state_.get_dx());
    const double inv2dy = 1 / (2 * state_.get_dy());

    for (int j = 1; j < state_.get_ny() - 1; ++j) {
        for (int i = 1; i < state_.get_nx() - 1; ++i) {
            computeLocalSpeed(i, j, inv2dx, inv2dy);
        }
    }
}

void FiniteDifferenceSolver::computeSpeedAndZeta() {
    const double inv2dx = 1 / (2 * state_.get_dx());
    const double inv2dy = 1 / (2 * state_.get_dy());
    const double invdx2 = 1 / (state_.get_dx() * state_.get_dx());
    const double invdy2 = 1 / (state_.get_dy() * state_.get_dy());

    for (int j = 1; j < state_.get_ny() - 1; ++j) {
        for (int i = 1; i < state_.get_nx() - 1; ++i) {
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

void FiniteDifferenceSolver::step() {
    solveVort(); // Get vorticity at t+dt using dzeta/dt=-F
    solveStream(); // Get the streamfunction at t+dt by solving the Poisson equation zeta=laplacian(psi)
    computeSpeed(); // Get speed at t+dt from the streamfunction
    prevState_ = state_;
    state_ = nextState_;
    ++t_;
}