#include "BarotropicVorticitySolver/FiniteDifference/grid.h"
#include "BarotropicVorticitySolver/FiniteDifference/finiteDifferenceSolver.h"

#include <iostream>
#include <cmath>

int main() {
    // Physical parameters
    double omega = 7.2921e-5;
    double lat = 45;

    // Finite difference parameters
    std::size_t nx = 10;
    std::size_t ny = 15;

    double dx = 1; //km
    double dy = 1;

    // Time stepping
    double dt = 1; // hour
    double nt = 48; // number of time step

    Grid grid = Grid(nx, ny, dx, dy);

    std::vector<Grid> hist(nt+1, grid); // vector of grid to store each time step

    std::vector<double> geo = generateGeopotential(nx, ny, dx, dy);
    initPsi(omega, lat, geo, hist[0]);
    
    for (int t_step = 0; t_step < nt ; ++t_step) {
        Grid& current = hist[t_step];
        Grid& next = hist[t_step+1];

        computeF(current);

        if (t_step == 0) {

        } else {
            
        }
    }

    std::cout << hist[0].psi(1, 2) << "\n"; 
}

std::vector<double> generateGeopotential(const size_t nx, 
                                         const size_t ny, 
                                         const double dx, 
                                         const double dy) {
    std::vector<double> geopotential;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            geopotential.push_back(50*std::sin(dx * i)+200);
        }
    }
    return geopotential;
}