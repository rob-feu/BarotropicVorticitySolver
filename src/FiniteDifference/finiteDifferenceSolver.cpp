#include "BarotropicVorticitySolver/FiniteDifference/finiteDifferenceSolver.h"
#include "BarotropicVorticitySolver/FiniteDifference/grid.h"
#include "BarotropicVorticitySolver/FiniteDifference/operators.h"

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

// Solve the vorticity equation
void FiniteDifferenceSolver::solveVort(int timeStepper) {
    size_t nx = state_.get_nx();
    size_t ny = state_.get_ny();

    if (state_.getGridType() == GridType::ArakawaC) {
        const double invdx = 1 / (state_.get_dx());
        const double invdy = 1 / (state_.get_dy());

        // Interpolate the speed components and zeta at the right points of evaluation
        // [0] : u on upper cell faces
        // [1] : v on right cell faces
        // [2] : zeta on upper cell faces
        // [3] : zeta on right cell faces
        std::vector<Field> interpolatedQuantities =  halfShift_interpolation(state_);

        if (timeStepper == 0) { // central diff
            for (int j = 1; j < ny - 1; ++j) {
                for (int i = 1; i < nx - 1; ++i) {
                    // Compute d(u*zeta)/dx at up-right cell corner
                    double duzetadx = (interpolatedQuantities[0].get(i+1, j, nx) * interpolatedQuantities[2].get(i+1, j, nx) - 
                                    interpolatedQuantities[0].get(i, j, nx) * interpolatedQuantities[2].get(i, j, nx)) * invdx;
                    // COmpute d(v*zeta)/dy at up-right cell corner
                    double dvzetady = (interpolatedQuantities[1].get(i, j+1, nx) * interpolatedQuantities[3].get(i, j+1, nx) - 
                                    interpolatedQuantities[1].get(i, j, nx) * interpolatedQuantities[3].get(i, j, nx)) * invdy;

                    state_.F(i, j) = duzetadx + dvzetady + beta_*average_hor_at(state_, state_.v(), i, j);

                    if (t_ == 0) { // Forward euler for the first time step
                        nextState_.zeta(i, j) = state_.zeta(i, j) - dt_ * state_.F(i, j);
                    } else { // Central difference
                        nextState_.zeta(i, j) = prevState_.zeta(i, j) - 2 * dt_ * state_.F(i, j);
                    }
                }
            }
        } else if (timeStepper == 1) { // rk4
            std::vector<Field> k;
            Grid tempState = state_;

            for (int n = 0; n < 4; ++n) {
                k.push_back(computeF(tempState, beta_));
                tempState.zeta() += - dt_ / 2 * k.at(n);
                poissonSolver.solve(tempState);
                computeSpeed(tempState);
            }

            nextState_.zeta() = state_.zeta() + dt_/6 * (k[0] + 2*k[1] + 2*k[2] + k[3]);
        }
        
    } else { // Collocated
        const double inv2dx = 1 / (2 * state_.get_dx());
        const double inv2dy = 1 / (2 * state_.get_dy());

        for (int j = 1; j < ny - 1; ++j) {
            for (int i = 1; i < nx - 1; ++i) {
                double duzetadx = (state_.u(i+1, j)*state_.zeta(i+1, j) - state_.u(i-1, j)*state_.zeta(i-1, j)) * inv2dx;
                double dvzetady = (state_.u(i, j+1)*state_.zeta(i, j+1) - state_.u(i, j-1)*state_.zeta(i, j-1)) * inv2dy;

                state_.F(i, j) = duzetadx + dvzetady + beta_*state_.v(i, j);

                if (t_ == 0) { // Forward euler for the first time step
                    nextState_.zeta(i, j) = state_.zeta(i, j) + dt_ * state_.F(i, j);
                } else { // Central difference
                    nextState_.zeta(i, j) = prevState_.zeta(i, j) + 2 * dt_ * state_.F(i, j);
                }
            }
        }
    }
}


Field FiniteDifferenceSolver::computeF(Grid& state, double beta) { // static method
    size_t nx = state.get_nx();
    size_t ny = state.get_ny();

    Field F = Field(nx*ny, 0.0, "F", Offset::UR_CORNER);

    if (state.getGridType() == GridType::ArakawaC) {
        const double invdx = 1 / (state.get_dx());
        const double invdy = 1 / (state.get_dy());

        // Interpolate the speed components and zeta at the right points of evaluation
        // [0] : u on upper cell faces
        // [1] : v on right cell faces
        // [2] : zeta on upper cell faces
        // [3] : zeta on right cell faces
        std::vector<Field> interpolatedQuantities =  halfShift_interpolation(state);

        for (int j = 1; j < ny - 1; ++j) {
            for (int i = 1; i < nx - 1; ++i) {
                // Compute d(u*zeta)/dx at up-right cell corner
                double duzetadx = (interpolatedQuantities[0].get(i+1, j, nx) * interpolatedQuantities[2].get(i+1, j, nx) - 
                                   interpolatedQuantities[0].get(i, j, nx) * interpolatedQuantities[2].get(i, j, nx)) * invdx;
                // COmpute d(v*zeta)/dy at up-right cell corner
                double dvzetady = (interpolatedQuantities[1].get(i, j+1, nx) * interpolatedQuantities[3].get(i, j+1, nx) - 
                                   interpolatedQuantities[1].get(i, j, nx) * interpolatedQuantities[3].get(i, j, nx)) * invdy;

                F(i, j, nx) = duzetadx + dvzetady + beta * average_hor_at(state, state.v(), i, j);
            }
        }
    } else { // Collocated
        const double inv2dx = 1 / (2 * state.get_dx());
        const double inv2dy = 1 / (2 * state.get_dy());

        for (int j = 1; j < ny - 1; ++j) {
            for (int i = 1; i < nx - 1; ++i) {
                double duzetadx = (state.u(i+1, j)*state.zeta(i+1, j) - state.u(i-1, j)*state.zeta(i-1, j)) * inv2dx;
                double dvzetady = (state.u(i, j+1)*state.zeta(i, j+1) - state.u(i, j-1)*state.zeta(i, j-1)) * inv2dy;

                F(i, j, nx) = duzetadx + dvzetady + beta * state.v(i, j);
            }
        }
    }

    return F;
}

void FiniteDifferenceSolver::computeSpeed() {
    if (state_.getGridType() == GridType::ArakawaC) {
        const double invdx = 1 / state_.get_dx();
        const double invdy = 1 / state_.get_dy();

        for (int j = 1; j < state_.get_ny() - 1; ++j) {
            for (int i = 1; i < state_.get_nx() - 1; ++i) {
                computeLocalSpeedComponents_bwd(i, j, invdx, invdy);
            }
        }
    } else {
        const double inv2dx = 1 / (2 * state_.get_dx());
        const double inv2dy = 1 / (2 * state_.get_dy());

        for (int j = 1; j < state_.get_ny() - 1; ++j) {
            for (int i = 1; i < state_.get_nx() - 1; ++i) {
                computeLocalSpeedComponents_ctrl(i, j, inv2dx, inv2dy);
            }
        }
    }
}

void FiniteDifferenceSolver::computeSpeed(Grid& state) {
    if (state.getGridType() == GridType::ArakawaC) {
        const double invdx = 1 / state.get_dx();
        const double invdy = 1 / state.get_dy();

        for (int j = 1; j < state.get_ny() - 1; ++j) {
            for (int i = 1; i < state.get_nx() - 1; ++i) {
                computeLocalSpeedComponents_bwd(state, i, j, invdx, invdy);
            }
        }
    } else {
        const double inv2dx = 1 / (2 * state.get_dx());
        const double inv2dy = 1 / (2 * state.get_dy());

        for (int j = 1; j < state.get_ny() - 1; ++j) {
            for (int i = 1; i < state.get_nx() - 1; ++i) {
                computeLocalSpeedComponents_ctrl(state, i, j, inv2dx, inv2dy);
            }
        }
    }
}

void FiniteDifferenceSolver::computeSpeedAndZeta() {
    if (state_.getGridType() == GridType::ArakawaC) {
        const double invdx = 1 / state_.get_dx();
        const double invdy = 1 / state_.get_dy();
        const double invdx2 = 1 / (state_.get_dx() * state_.get_dx());
        const double invdy2 = 1 / (state_.get_dy() * state_.get_dy());

        for (int j = 1; j < state_.get_ny() - 1; ++j) {
            for (int i = 1; i < state_.get_nx() - 1; ++i) {
                computeLocalSpeedComponents_bwd(i, j, invdx, invdy);
                state_.zeta(i, j) = laplacian_at(state_, state_.psi(), i, j, invdx2, invdy2); // Compute the vorticity from the Laplacian of the streamfunction.
            }
        }
    } else {
        const double inv2dx = 1 / (2 * state_.get_dx());
        const double inv2dy = 1 / (2 * state_.get_dy());
        const double invdx2 = 1 / (state_.get_dx() * state_.get_dx());
        const double invdy2 = 1 / (state_.get_dy() * state_.get_dy());

        for (int j = 1; j < state_.get_ny() - 1; ++j) {
            for (int i = 1; i < state_.get_nx() - 1; ++i) {
                computeLocalSpeedComponents_ctrl(i, j, inv2dx, inv2dy);
                state_.zeta(i, j) = laplacian_at(state_, state_.psi(), i, j, invdx2, invdy2); // Compute the vorticity from the Laplacian of the streamfunction.
            }
        }
    }
}

/**
 * Compute the horizontal speed components with the streamfunction (central difference).
 */
void FiniteDifferenceSolver::computeLocalSpeedComponents_ctrl(size_t i, size_t j, 
                                                              const double& inv2dx, const double& inv2dy) {
    state_.u(i, j) = -d_dy_ctrl_at(state_, state_.psi(), i, j, inv2dy);
    state_.v(i, j) = d_dx_ctrl_at(state_, state_.psi(), i, j, inv2dx);
}

/**
 * static version
 */
void FiniteDifferenceSolver::computeLocalSpeedComponents_ctrl(Grid& state, size_t i, size_t j, 
                                                              const double& inv2dx, const double& inv2dy) {
    state.u(i, j) = -d_dy_ctrl_at(state, state.psi(), i, j, inv2dy);
    state.v(i, j) = d_dx_ctrl_at(state, state.psi(), i, j, inv2dx);
}

/**
 * Compute the horizontal speed components with the streamfunction (backward difference).
 */
void FiniteDifferenceSolver::computeLocalSpeedComponents_bwd(size_t i, size_t j, 
                                                              const double& invdx, const double& invdy) {
    state_.u(i, j) = -d_dy_bwd_at(state_, state_.psi(), i, j, invdy);
    state_.v(i, j) = d_dx_bwd_at(state_, state_.psi(), i, j, invdx);
}

/**
 * static version
 */
void FiniteDifferenceSolver::computeLocalSpeedComponents_bwd(Grid& state, size_t i, size_t j, 
                                                              const double& invdx, const double& invdy) {
    state.u(i, j) = -d_dy_bwd_at(state, state.psi(), i, j, invdy);
    state.v(i, j) = d_dx_bwd_at(state, state.psi(), i, j, invdx);
}

/**
 * Interpolate the speed components and the vorticity for the Arakawa C grid
 * 
 * Interpolate u on the upper faces (i, j+1/2)
 * Interpolate v on the right faces (i+1/2, j)
 * Interpolate zeta on the upper faces (i, j+1/2)
 */
std::vector<Field> FiniteDifferenceSolver::halfShift_interpolation(Grid& state) {
    Field interp_u = Field(state.get_nx()*state.get_ny(), 0.0, "int_u", Offset::UP_FACE);
    Field interp_v = Field(state.get_nx()*state.get_ny(), 0.0, "int_v", Offset::RIGHT_FACE);
    Field interp_up_zeta = Field(state.get_nx()*state.get_ny(), 0.0, "int_up_vort", Offset::UP_FACE);
    Field interp_right_zeta = Field(state.get_nx()*state.get_ny(), 0.0, "int_right_vort", Offset::RIGHT_FACE);

    for (int j = 1; j < state.get_ny() - 1; ++j) {
        for (int i = 1; i < state.get_nx() - 1; ++i) {
            interp_u.set(average_upleft_at(state, state.u(), i, j), i, j, state.get_nx());
            interp_v.set(average_downright_at(state, state.v(), i, j), i, j, state.get_nx());
            interp_up_zeta.set(average_hor_at(state, state.zeta(), i, j), i, j, state.get_nx());
            interp_right_zeta.set(average_vert_at(state, state.zeta(), i, j), i, j, state.get_nx());
        }
    }

    return std::vector<Field> {interp_u, interp_v, interp_up_zeta, interp_right_zeta};
}

void FiniteDifferenceSolver::step() {
    solveVort(1); // Get vorticity at t+dt using dzeta/dt=-F
    poissonSolver.solve(state_); // Get the streamfunction at t+dt by solving the Poisson equation zeta=laplacian(psi)
    computeSpeed(); // Get speed at t+dt from the streamfunction
    prevState_ = state_;
    state_ = nextState_;
    ++t_;
}