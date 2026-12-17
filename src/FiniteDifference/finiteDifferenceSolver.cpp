#include "BarotropicVorticitySolver/FiniteDifference/finiteDifferenceSolver.h"

void initPsi(const double& coriolisParam, 
             const double& latitude, 
             const std::vector<double>& geopotential, 
             Grid& grid) {
    const double pi = 3.14159;
    double f0 = 2*coriolisParam*std::sin(latitude*pi/180);
    
    std::vector<double> psi;
    for (const double& g : geopotential) {
        psi.push_back(g/f0);
    }
    grid.setPsi(psi);
}

void computeF(Grid& grid) {
    
}

/**
 * Compute the horizontal speed components with the streamfunction.
 */
void computeSpeed(Grid& grid) {
    double d = grid.get_d();

    for (int j = 0; j < grid.get_ny(); ++j) {
        for (int i = 0; i < grid.get_nx(); ++i) {
            grid.u(i, j) = (grid.psi(i, j-1) - grid.psi(i, j+1))/(2*d);
            grid.v(i, j) = (grid.psi(i+1, j) - grid.psi(i-1, j))/(2*d);
        }
    }
}



/**
 * Compute the vorticity from the Laplacian of the streamfunction.
 */
void computeZeta(Grid& grid) {
    double d = grid.get_d();

    for (int j = 0; j < grid.get_ny(); ++j) {
        for (int i = 0; i < grid.get_nx(); ++i) {
            grid.zeta(i, j) = (grid.psi(i+1, j) + grid.psi(i-1, j) + 
                               grid.psi(i, j-1) + grid.psi(i, j-1) - 
                               4*grid.psi(i, j))/(d*d);
        }
    }
}