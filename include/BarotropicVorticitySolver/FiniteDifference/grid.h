#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>
#include <array>
#include <unordered_map>

#include "BarotropicVorticitySolver/FiniteDifference/field.h"
#include "BarotropicVorticitySolver/FiniteDifference/physicalQuantities.h"

/** 
 * Enum for the avaible grid type
 */
enum GridType {
    Collocated,
    ArakawaC
};

/**
 * Grid class which store the physical field variables.
 * 
 * The arrays are stored in a vector of double starting from the lower row.
 * e.g. for nx=4 and ny=3:
 * 9--10-11-12
 * |  |  |  |
 * 5--6--7--8   ->   1 - 2 - 3 - 4 - 5 ...
 * |  |  |  |
 * 1--2--3--4
 * 
 * The x direction correspond to the column index i
 * and the y direction correponds to the row index j.
 * 
 * An element at column i and line j is referenced by: array(j*nx+i)
 * 
 * Depending on the grid type, the physical quantities may be defined on some offset grid points (see the different Arakawa grid type)
 */

class Grid {
    private:
        std::size_t nx_;
        std::size_t ny_;
        double dx_;
        double dy_;

        bool useGhostCells;

        GridType gridType_;

        Field psi_;
        Field u_;
        Field v_;
        Field zeta_;
        Field F_;  

        /**
         * Return the offset for the current physical quantities from the selected gridType.
         */
        static Offset getOffsetFromGridType(GridType gridType, PhysicalQuantities pq) {
            switch (gridType) {
                case GridType::Collocated:
                    return Offset::CENTER;

                case GridType::ArakawaC:
                    switch (pq) {
                        case PhysicalQuantities::Psi:
                        case PhysicalQuantities::Zeta:
                        case PhysicalQuantities::F: 
                            return Offset::UR_CORNER;
                        case PhysicalQuantities::U:
                            return Offset::RIGHT_FACE;
                        case PhysicalQuantities::V:
                            return Offset::UP_FACE;
                    }
                    return Offset::CENTER;
            }
            return Offset::CENTER;
        };

    public:
        Grid(std::size_t nx, std::size_t ny, 
             double dx, double dy, 
             GridType gridType = GridType::Collocated,
             const double init=0.0, const bool& useGhostCells=true)
             : nx_(useGhostCells ? nx + 2 : nx), 
               ny_(useGhostCells ? ny + 2 : ny), 
               dx_(dx), 
               dy_(dy), 
               psi_(Field(nx_*ny_, init, "psi", getOffsetFromGridType(gridType, PhysicalQuantities::Psi))), 
               u_(Field(nx_*ny_, init, "u", getOffsetFromGridType(gridType, PhysicalQuantities::U))),
               v_(Field(nx_*ny_, init, "v", getOffsetFromGridType(gridType, PhysicalQuantities::V))),
               zeta_(Field(nx_*ny_, init, "vort", getOffsetFromGridType(gridType, PhysicalQuantities::Zeta))),
               F_(Field(nx_*ny_, init, "F", getOffsetFromGridType(gridType, PhysicalQuantities::F))) {}
        
        // Getter
        // Get the value of a field from the current grid object
        double& get(Field& field, size_t i, size_t j);

        double& psi(size_t i, size_t j);
        double& u(size_t i, size_t j);
        double& v(size_t i, size_t j);
        double& zeta(size_t i, size_t j);
        double& F(size_t i, size_t j);

        Field& psi();
        Field& u();
        Field& v();
        Field& zeta();
        Field& F();

        auto getFields() {return std::array<std::reference_wrapper<Field>, 5> {psi_, u_, v_, zeta_, F_};};
        Field& getFieldFromName(std::string name) {
            if (psi_.getName() == name) {return psi_;}
            else if (u_.getName() == name) {return u_;}
            else if (v_.getName() == name) {return v_;}
            else if (zeta_.getName() == name) {return zeta_;}
            else if (F_.getName() == name) {return F_;}
            else {throw std::invalid_argument("Invalid name");}
        };

        const size_t& get_nx();
        const size_t& get_ny();

        double& get_dx();
        double& get_dy();
        double& get_d();

        GridType& getGridType() {return gridType_;}
        
        // Setter
        void set(Field& field, double val, size_t i, size_t j);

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