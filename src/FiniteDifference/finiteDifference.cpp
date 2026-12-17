#include "BarotropicVorticitySolver/FiniteDifference/finiteDifference.h"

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
    int a = 0;
}

