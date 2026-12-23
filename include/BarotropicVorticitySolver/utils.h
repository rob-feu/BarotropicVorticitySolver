#pragma once

#include "iostream"
#include "fstream"
#include "filesystem"

#include "BarotropicVorticitySolver/FiniteDifference/field.h"
#include "BarotropicVorticitySolver/FiniteDifference/grid.h"

void writeStateToFile(std::string fileName, Grid& grid) {
    std::filesystem::remove(fileName);// Delete existing file

    std::ofstream out (fileName);
    if (out.is_open()) {
        out << "# nx=" << grid.get_nx();
        out << " ny=" << grid.get_ny();
        out << " dx=" << grid.get_dx();
        out << " dy=" << grid.get_dy();
        out << std::endl;

        for (Field f : grid.getFields()) {
            out << "# " << f.getName() << std::endl;
            for (size_t j=0; j < grid.get_ny(); ++j) {
                for (size_t i=0; i < grid.get_nx(); ++i) {
                    out << f.get(j * grid.get_nx() + i);
                    if (j != grid.get_ny() - 1 || i < grid.get_nx()-1) {
                        out << ";";
                    }
                }
            }
            out << std::endl;
        }
        out.close();
    } else {
        std::cout << "Unable to open " << fileName  << std::endl;
    }
}

void writeHistToFile(std::string fileName, std::vector<Grid>& hist, double dt) {
    std::filesystem::remove(fileName);// Delete existing file

    std::ofstream out (fileName, std::ios::app);
    if (out.is_open()) {
        out << "# nx=" << hist.at(0).get_nx();
        out << " ny=" << hist.at(0).get_ny();
        out << " dx=" << hist.at(0).get_dx();
        out << " dy=" << hist.at(0).get_dy();
        out << " nt=" << hist.size();
        out << " dt=" << dt;
        out << std::endl;

        for (Field f : hist.at(0).getFields()) {
            out << "# " << f.getName() << std::endl;
            for (Grid grid : hist) {
                for (size_t j=0; j < grid.get_ny(); ++j) {
                    for (size_t i=0; i < grid.get_nx(); ++i) {
                        out << grid.getFieldFromName(f.getName()).get(j * grid.get_nx() + i);
                        if (j != grid.get_ny() - 1 || i < grid.get_nx()-1) {
                            out << ";";
                        }
                    }
                }
                out << std::endl;
            }
            
            
        }
        out.close();
    } else {
        std::cout << "Unable to open " << fileName  << std::endl;
    }
}