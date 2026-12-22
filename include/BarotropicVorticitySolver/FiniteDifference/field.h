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

        // Set the value at the given index
        void set(double val, size_t idx) {data_[idx] = val;};
        // Set the value at the virtual (i, j) coordinates following a row major convention
        void set(double val, size_t i, size_t j, size_t row_size) {data_[j * row_size + i] = val;};
        // Set the whole array
        void set(std::vector<double>& data) {data_ = data;}

        double& get(size_t idx) {return data_.at(idx);};
        double& get(size_t i, size_t j, size_t row_size) {return data_[j * row_size + i];};

        Offset& getOffset() {return offset_;};
};