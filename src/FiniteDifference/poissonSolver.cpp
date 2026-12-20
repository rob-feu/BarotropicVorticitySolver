#include "BarotropicVorticitySolver/FiniteDifference/poissonSolver.h"

PoissonSolver::PoissonSolver(size_t nx, size_t ny, double& dx, double& dy, bool useGhostCells) {
    size_t intNx;
    size_t intNy;
    if (useGhostCells) {
        intNx = nx - 2;
        intNy = ny - 2;
    } else {
        intNx = nx;
        intNy = ny;
    }

    // Array of triplet stroring the location and the value of each non-zero location to be put in tha A matrix.
    std::vector<Eigen::Triplet<double>> triplArr;
    // Finite diff. Laplacian couples 5 nodes, so 5 non-zero entries per row for the interior node 
    // and 2 non-zero entries per row for the ghost cells (boundary condition):
    triplArr.reserve(5 * intNx * intNy + 2 * (nx*ny-(intNx*intNy)));

    
}