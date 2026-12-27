#pragma once

#include <cstddef>
#include <string>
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
        std::string name_; 
        Offset offset_;

    public:
        Field(std::size_t size, double init, const std::string& name, const Offset& offset) 
            : data_(std::vector<double>(size, init)), name_(name), offset_(offset) {}

        double& operator()(size_t i, size_t j, size_t row_size) {return data_[j * row_size + i];};
        
        // * operator overloading for scalar multiplication
        Field& operator*=(double scalar) {
            for (double& val : data_) {
                val *= scalar;
            }
            return *this;
        }

        // Field * scalar
        friend Field operator*(Field leftSide, double scalar) {
            leftSide *= scalar;
            return leftSide;
        }

        // scalar * Field
        friend Field operator*(double scalar, Field rightSide) {
            rightSide *= scalar;
            return rightSide;
        }

        // + operator overloading for elementwise array addition
        Field& operator+=(const Field& objectToAdd) {
            if (data_.size() != objectToAdd.data_.size()) {
                throw std::invalid_argument("Arrays must be of the same size");
            }
            for (size_t i = 0; i < data_.size(); ++i) {
                data_.at(i) += objectToAdd.data_.at(i);
            }
            return *this;
        }

        // Field + Field
        friend Field operator+(Field leftSide, const Field& rightSide) {
            leftSide += rightSide;
            return leftSide;
        }

        // Set the value at the given index
        void set(double val, size_t idx) {data_[idx] = val;};
        // Set the value at the virtual (i, j) coordinates following a row major convention
        void set(double val, size_t i, size_t j, size_t row_size) {data_[j * row_size + i] = val;};
        // Set the whole array
        void set(std::vector<double>& data) {data_ = data;}

        double& get(size_t idx) {return data_.at(idx);};
        double& get(size_t i, size_t j, size_t row_size) {return data_[j * row_size + i];};

        std::string& getName() {return name_;};

        Offset& getOffset() {return offset_;};
};