#include "BarotropicVorticitySolver/FiniteDifference/poissonSolver.h"

void PoissonSolver::assembleMatrix() {
    size_t intNx_node = nx_ - 3;
    size_t intNy_node = ny_ - 3;
    size_t Nfixed_node = nx_ * ny_ - (intNx_node * intNy_node);


    // Array of triplet stroring the location and the value of each non-zero location to be put in tha A matrix.
    std::vector<Eigen::Triplet<double>> triplArr;
    // Finite diff. Laplacian couples 5 nodes, so 5 non-zero entries per row for the interior nodes 
    // and 1 non-zero entries per row for the boundary and ghost cells (free slip boundary condition):
    triplArr.reserve(5 * intNx_node * intNy_node + Nfixed_node);

    // Coefficients for the 5-point Laplacian
    // psi_i,j -> -2*(1/dx^2 + 1/dy^2) 
    // psi_i+1,j and psi_i-1,j -> 1/dx^2*
    // psi_i,j+1 and psi_i,j-1 -> 1/dy^2
    double invdx2 = 1 / (dx_ * dx_);
    double invdy2 = 1 / (dy_ * dy_);
    double sumInv = -2 * (invdx2 + invdy2);

    for (size_t j=0; j < ny_; ++j) {
        for (size_t i=0; i < nx_; ++i) {
            const bool isInterior = (i >= 1) && (i <= nx_-3) && (j >= 1) && (j <= ny_-3);
            size_t linIdx = j * nx_ + i;

            if(!isInterior) {
                triplArr.emplace_back(linIdx, linIdx, 1.0); // 1 * psi_i,j = zeta_ij = 0 for no normal flow at the boundaries
            } else {
                triplArr.emplace_back(linIdx, linIdx, sumInv);
                triplArr.emplace_back(linIdx, j * nx_ + (i+1), invdx2);
                triplArr.emplace_back(linIdx, j * nx_ + (i-1), invdx2);
                triplArr.emplace_back(linIdx, (j+1) * nx_ + i, invdy2);
                triplArr.emplace_back(linIdx, (j-1) * nx_ + i, invdy2);
            }
        }
    }

    A_.setFromTriplets(triplArr.begin(), triplArr.end());
    A_.makeCompressed();
}

void PoissonSolver::factorizeMatrix() {
    solver_.compute(A_);
}

void PoissonSolver::solve(Grid& g) {
    b_.setZero();

    for (size_t j=1; j <= ny_ - 3; ++j) {
        for (size_t i=1; i <= nx_ - 3; ++i) {
            b_[j * nx_ +i] = g.zeta(i, j);
        }
    }

    x_ = solver_.solve(b_);
    for (size_t j=0; j < ny_; ++j) {
        for (size_t i=0; i < nx_; ++i) {
            g.psi(i, j) = x_[j * nx_ + i];
        }
    }
}