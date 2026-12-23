#include "BarotropicVorticitySolver/FiniteDifference/grid.h"
#include "BarotropicVorticitySolver/FiniteDifference/finiteDifferenceSolver.h"
#include "BarotropicVorticitySolver/utils.h"

#include <gtest/gtest.h>
#include <iostream>
#include <cmath>

std::vector<double> generateGeopotential(const size_t nx, 
                                         const size_t ny, 
                                         const double dx, 
                                         const double dy) {
    std::vector<double> geopotential;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            geopotential.push_back(50*std::sin(dx * i) + 45*std::cos(dy * j)+200);
        }
    }
    return geopotential;
}

TEST(SolverTest, checkInitialization_collocated) {
    // Physical parameters
    const double omega = 7.2921e-5;
    const double lat = 45;
    const double beta = 2;

    // Finite difference parameters
    const std::size_t nx = 2;
    const std::size_t ny = 2;

    double dx = 1; //km
    double dy = 1;

    // Time stepping
    const double dt = 1; // hour
    const int nt = 10; // number of time step

    Grid initialGrid = Grid(nx, ny, dx, dy, GridType::Collocated);

    std::vector<double> geo = generateGeopotential(nx+2, ny+2, dx, dy);

    FiniteDifferenceSolver slvr = FiniteDifferenceSolver(initialGrid, beta, dt, nt);

    slvr.initialization(omega, lat, geo);

    ASSERT_NE(slvr.getState().psi(1, 2), 0);
}

TEST(SolverTest, checkInitialization_arakawaC) {
    // Physical parameters
    const double omega = 7.2921e-5;
    const double lat = 45;
    const double beta = 2;

    // Finite difference parameters
    const std::size_t nx = 2;
    const std::size_t ny = 2;

    double dx = 1; //km
    double dy = 1;

    // Time stepping
    const double dt = 1; // hour
    const int nt = 10; // number of time step

    Grid initialGrid = Grid(nx, ny, dx, dy, GridType::ArakawaC);

    std::vector<double> geo = generateGeopotential(nx+2, ny+2, dx, dy);

    FiniteDifferenceSolver slvr = FiniteDifferenceSolver(initialGrid, beta, dt, nt);

    slvr.initialization(omega, lat, geo);

    ASSERT_NE(slvr.getState().psi(1, 2), 0);
}

TEST(SolverTest, checkStep_collocated) {
    // Physical parameters
    const double omega = 7.2921e-5;
    const double lat = 45;
    const double beta = 2;

    // Finite difference parameters
    std::size_t nx = 2;
    std::size_t ny = 2;

    double dx = 1; //km
    double dy = 1;

    // Time stepping
    const double dt = 1; // hour
    const int nt = 10; // number of time step

    Grid initialGrid = Grid(nx, ny, dx, dy, GridType::Collocated);

    std::vector<Grid> hist; // vector of grid to store each time step
    hist.reserve(nt+1);

    std::vector<double> geo = generateGeopotential(nx+2, ny+2, dx, dy);

    FiniteDifferenceSolver slvr = FiniteDifferenceSolver(initialGrid, beta, dt, nt);

    slvr.initialization(omega, lat, geo);
    hist.push_back(slvr.getState());
    
    for (int t_step = 0; t_step < nt ; ++t_step) {
        slvr.step();

        hist.push_back(slvr.getPrevState());
        std::cout << hist.at(t_step).u(1, 1) << "\n";
    }
}

TEST(SolverTest, checkStep_arakawaC) {
    // Physical parameters
    const double omega = 7.2921e-5;
    const double lat = 45;
    const double beta = 2;

    // Finite difference parameters
    std::size_t nx = 2;
    std::size_t ny = 2;

    double dx = 1; //km
    double dy = 1;

    // Time stepping
    const double dt = 1; // hour
    const int nt = 3; // number of time step

    Grid initialGrid = Grid(nx, ny, dx, dy, GridType::ArakawaC);

    std::vector<Grid> hist; // vector of grid to store each time step
    hist.reserve(nt+1);

    std::vector<double> geo = generateGeopotential(nx+2, ny+2, dx, dy);

    FiniteDifferenceSolver slvr = FiniteDifferenceSolver(initialGrid, beta, dt, nt);

    slvr.initialization(omega, lat, geo);
    hist.push_back(slvr.getState());
    
    for (int t_step = 0; t_step < nt-1 ; ++t_step) {
        slvr.step();

        hist.push_back(slvr.getPrevState());
    }

    writeHistToFile("results.dat", hist, dt);
}