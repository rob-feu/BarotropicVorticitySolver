#pragma once

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

class RkTimeStepper {
    private:
        Field k1;
        Field k2;
        Field k3;
        Field k4;

        double h;

        Grid currentState_;

    public:
        RkTimeStepper(double dt, Grid& currentState) 
            : h(dt), currentState_(currentState), 
              k1(currentState.F()), 
              k2(currentState.F()), 
              k3(currentState.F()), 
              k4(currentState.F()) {}

        void stepForward();

        void computek();
};