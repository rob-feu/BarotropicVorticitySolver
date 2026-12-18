#pragma once

#include <cstddef>
#include <vector>
#include <unordered_map>

/**
 * Grid class which store the physical field variables.
 * 
 * The arrays are stored in a vector of double. 
 * e.g. for nx=4 and ny=3:
 * 1--2--3--4
 * |  |  |  |
 * 5--6--7--8   ->   1 - 2 - 3 - 4 - 5 ...
 * |  |  |  |
 * 9--1o-11-12
 * 
 * The x direction correspond to the column index i
 * and the y direction correponds to the row index j.
 * 
 * An element at column i and line j is referenced by: array(i*ny+j)
 * 
 * 
 */

class Grid {
    private:
        std::size_t nx_;
        std::size_t ny_;
        double dx_;
        double dy_;

        bool useGhostCells;

        std::vector<double> psi_;
        std::vector<double> u_;
        std::vector<double> v_;
        std::vector<double> zeta_;
        std::vector<double> F_;

        // Get the value of a field from the current grid object
        double& get(std::vector<double>& field, 
                    size_t i, size_t j);

    public:
        Grid(std::size_t& nx, std::size_t& ny, 
             double& dx, double& dy, const double& init=0.0, const bool& useGhostCells=true) 
             : dx_(dx), 
               dy_(dy) {
                if (useGhostCells == true) {
                    nx_ = nx + 2;
                    ny_ = ny + 2;
                } else {
                    nx_ = nx;
                    ny_ = ny;
                }

                psi_ = std::vector<double>(nx_*ny_, init);
                u_ = std::vector<double>(nx_*ny_, init);
                v_ = std::vector<double>(nx_*ny_, init);
                zeta_ = std::vector<double>(nx_*ny_, init);
                F_ = std::vector<double>(nx_*ny_, init);
            }
        
        // Getter
        double& psi(size_t i, size_t j);
        double& u(size_t i, size_t j);
        double& v(size_t i, size_t j);
        double& zeta(size_t i, size_t j);
        double& F(size_t i, size_t j);

        const size_t& get_nx();
        const size_t& get_ny();

        double& get_dx();
        double& get_dy();
        double& get_d();
        
        // Setter
        void setPsi(double val, size_t i, size_t j);
        void setU(double val, size_t i, size_t j);
        void setV(double val, size_t i, size_t j);
        void setZeta(double val, size_t i, size_t j);
        void setF(double val, size_t i, size_t j);

        void setPsi(std::vector<double>& arr);
        void setU(std::vector<double>& arr);
        void setV(std::vector<double>& arr);
        void setZeta(std::vector<double>& arr);
        void setF(std::vector<double>& arr);

        // More
        const size_t size();

        // Boundary conditions
        // for a rectangular grid, the boundaries are the first and last rows and columns.
        std::unordered_map<size_t, double> leftBound;
        std::unordered_map<size_t, double> rightBound;
        std::unordered_map<size_t, double> lowBound;
        std::unordered_map<size_t, double> upBound;

};