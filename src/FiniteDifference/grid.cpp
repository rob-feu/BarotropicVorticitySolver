#include <stdexcept>

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

// Constructor
Grid::Grid(std::size_t& nx, std::size_t& ny, 
           double& dx, double& dy, 
           const double& init, const bool& useGhostCells) 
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

// Setter
void Grid::setPsi(double val, size_t i, size_t j) {psi_[j * nx_ + i] = val;};
void Grid::setU(double val, size_t i, size_t j) {u_[j * nx_ + i] = val;};
void Grid::setV(double val, size_t i, size_t j) {v_[j * nx_ + i] = val;};
void Grid::setZeta(double val, size_t i, size_t j) {zeta_[j * nx_ + i] = val;};
void Grid::setF(double val, size_t i, size_t j) {F_[j * nx_ + i] = val;};

void Grid::setPsi(std::vector<double>& arr) {psi_ = arr;};
void setU(std::vector<double>& arr);
void setV(std::vector<double>& arr);
void setZeta(std::vector<double>& arr);
void setF(std::vector<double>& arr);

// Getter

// Get the value of a field from the current grid object
double& Grid::get(std::vector<double>& field, 
                         size_t i, size_t j) {
    return field.at(j * nx_ + i);
}

double& Grid::psi(size_t i, size_t j) {return get(psi_, i, j);} 
double& Grid::u(size_t i, size_t j) {return get(u_, i, j);}
double& Grid::v(size_t i, size_t j) {return get(v_, i, j);}
double& Grid::zeta(size_t i, size_t j) {return get(zeta_, i, j);}
double& Grid::F(size_t i, size_t j) {return get(F_, i, j);}

const size_t& Grid::get_nx() {return nx_;}
const size_t& Grid::get_ny() {return ny_;}

double& Grid::get_dx() {return dx_;}
double& Grid::get_dy() {return dy_;}
double& Grid::get_d() {
    if (dx_ == dy_) {
        return dx_;
    } else {
        throw std::runtime_error("The cell size along x and y are not the same. "
                                 "Consider calling Grid::get_dx() or Grid::get_dy() "
                                 "depending on your need");
    }
}

// More
const size_t Grid::size() {return nx_*ny_;}