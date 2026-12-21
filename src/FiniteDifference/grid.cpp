#include <stdexcept>

#include "BarotropicVorticitySolver/FiniteDifference/grid.h"
#include "BarotropicVorticitySolver/FiniteDifference/physicalQuantities.h"

// Setter
void Grid::set(Field& field, double val, size_t i, size_t j) {field.set(val, j * nx_ + i);};

void Grid::setPsi(double val, size_t i, size_t j) {psi_.set(val, j * nx_ + i);};
void Grid::setU(double val, size_t i, size_t j) {u_.set(val, j * nx_ + i);};
void Grid::setV(double val, size_t i, size_t j) {v_.set(val, j * nx_ + i);};
void Grid::setZeta(double val, size_t i, size_t j) {zeta_.set(val, j * nx_ + i);};
void Grid::setF(double val, size_t i, size_t j) {F_.set(val, j * nx_ + i);};

void Grid::setPsi(std::vector<double>& arr) {psi_.set(arr);};
void Grid::setU(std::vector<double>& arr) {u_.set(arr);};
void Grid::setV(std::vector<double>& arr) {v_.set(arr);};
void Grid::setZeta(std::vector<double>& arr) {zeta_.set(arr);};
void Grid::setF(std::vector<double>& arr) {F_.set(arr);};

// Getter
// Get the value of a field from the current grid object
double& Grid::get(Field& field, size_t i, size_t j) {
    return field.get(j * nx_ + i);
}

double& Grid::psi(size_t i, size_t j) {return get(psi_, i, j);} 
double& Grid::u(size_t i, size_t j) {return get(u_, i, j);}
double& Grid::v(size_t i, size_t j) {return get(v_, i, j);}
double& Grid::zeta(size_t i, size_t j) {return get(zeta_, i, j);}
double& Grid::F(size_t i, size_t j) {return get(F_, i, j);}

Field& Grid::psi() {return psi_;};
Field& Grid::u() {return u_;};
Field& Grid::v() {return v_;};
Field& Grid::zeta() {return zeta_;};
Field& Grid::F() {return F_;};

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