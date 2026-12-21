#include "BarotropicVorticitySolver/FiniteDifference/grid.h"
#include "BarotropicVorticitySolver/FiniteDifference/finiteDifferenceSolver.h"

#include <gtest/gtest.h>
#include <iostream>
#include <cmath>

TEST(GridTest, gridObject) {
    // Grid parameters
    std::size_t nx = 2;
    std::size_t ny = 2;

    double dx = 1;
    double dy = 1;

    Grid initialGrid = Grid(nx, ny, dx, dy);
}