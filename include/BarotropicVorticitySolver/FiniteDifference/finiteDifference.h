#pragma once

#include <cstddef>
#include <vector>
#include <cmath>

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

void initPsi(const double& coriolisParam, 
             const double& latitude, 
             const std::vector<double>& geopotential, 
             Grid& grid);

void computeF(Grid& grid);

std::vector<double> generateGeopotential(const size_t nx, 
                                         const size_t ny, 
                                         const double dx, 
                                         const double dy);

void computeSpeed(Grid& grid);

void computeZeta(Grid& grid);