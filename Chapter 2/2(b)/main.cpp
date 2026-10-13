#include <iostream>
#include <vector>
#include <cmath>

#include "gll.h"
#include "matrixMath.h"

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

// Linear mapping
double chi(double xi, double a, double b){
    return 0.5 * (1 - xi) * a + 0.5 * (1 + xi) * b;
}

vector map_points(const vector& xi, const double a, const double b){
    vector mapped_points{};
    mapped_points.resize(xi.size());

    for (std::size_t i = 0; i < xi.size(); ++i){
        mapped_points[i] = chi(xi[i], a, b);
    }
    return mapped_points;
}

double calcJacobian(double a, double b){
    return 2 / (b - a);
}

// Main
int main(){
    const double a{5.0};
    const double b{10.0};

    for (int Q = 7; Q <= 9; ++Q){
        // Xi
        vector xi{};
        getGLL(Q, xi);
        
        // Setting up diff matrix in quadrature domain
        vector L_Vec{ legendreVec(xi, Q) };
        matrix diffMatrix{ buildDiffMatrix(L_Vec, xi, Q) };

        // Mapping quadrature points to function domain
        vector mappedX{ map_points(xi, a, b) };

        // Sample function in function domain
        vector mappedU{ buildUVec(Q, mappedX, 1.0, 7) };

        // Use differential matrix
        vector approxVec{ matrixVectorMultiply(diffMatrix, mappedU) };

        // Stretch answer
        double jacobian{ calcJacobian(a, b) };
        vector mappedVec{ buildUVec(Q, approxVec, jacobian, 1.0) };

        // True answer
        vector ansVec{ buildUVec(Q, mappedX, 7.0, 6) };

        std::cout << Q << ":\n";
        compareVec(mappedVec, ansVec);
    }

    return 0;
}