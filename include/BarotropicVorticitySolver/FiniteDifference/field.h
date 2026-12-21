#pragma once

#include <cstddef>
#include <vector>

/**
 * Offset enum to identify the location of a field on a grid
 */
enum Offset {
    CENTER,

    RIGHT_FACE,
    UP_FACE,

    UR_CORNER // Up-right corner
};

/**
 * Field class to store a physical quantity on a grid as a 1D double 
 * vector and link the actual location of these data on the grid 
 * with the offset attribute.
 */
class Field {
    private:
        std::vector<double> data_;
        Offset offset_;

    public:
        Field(std::size_t size, double init, const Offset& offset) : data_(std::vector<double>(size, init)), offset_(offset) {}

        void set(double val, size_t idx) {data_[idx] = val;};
        void set(std::vector<double>& data) {data_ = data;}

        double& get(size_t idx) {return data_.at(idx);};

        Offset& getOffset() {return offset_;};
};