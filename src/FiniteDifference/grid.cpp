#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

// Setter
void Grid::setPsi(double val, size_t i, size_t j) {psi_[i * ny_ + j] = val;};
void Grid::setU(double val, size_t i, size_t j) {u_[i * ny_ + j] = val;};
void Grid::setV(double val, size_t i, size_t j) {v_[i * ny_ + j] = val;};
void Grid::setZeta(double val, size_t i, size_t j) {zeta_[i * ny_ + j] = val;};
void Grid::setF(double val, size_t i, size_t j) {F_[i * ny_ + j] = val;};

void Grid::setPsi(std::vector<double>& arr) {psi_ = arr;};
void setU(std::vector<double>& arr);
void setV(std::vector<double>& arr);
void setZeta(std::vector<double>& arr);
void setF(std::vector<double>& arr);

// Getter

// Get the value of a field from the current grid object
double& Grid::get(std::vector<double>& field, 
                         size_t i, size_t j) {
    return field[i * ny_ + j];
}

double& Grid::psi(size_t i, size_t j) {return get(psi_, i, j);} 
double& Grid::u(size_t i, size_t j) {return get(u_, i, j);}
double& Grid::v(size_t i, size_t j) {return get(v_, i, j);}
double& Grid::zeta(size_t i, size_t j) {return get(zeta_, i, j);}
double& Grid::F(size_t i, size_t j) {return get(F_, i, j);}

// More
const size_t Grid::size() {return nx_*ny_;}