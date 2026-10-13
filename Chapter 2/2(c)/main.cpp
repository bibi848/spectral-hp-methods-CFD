#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>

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

vector buildFx(vector& x, int Q){
    vector newVec{initialiseVector(Q)};

    for (int i = 0; i < Q; ++i){
        newVec[i] = std::cos(x[i]);
    }
    return newVec;
}

vector buildWeights(int Q, vector& L_Vec){
    vector newVec{ initialiseVector(Q) };

    for (int i = 0; i < Q; ++i){
        newVec[i] = (2.0) / (Q * (Q - 1) * L_Vec[i] * L_Vec[i]);
    }

    return newVec;
}

double integrate(const vector& xi, const vector& wi){
    double I{0.0};
    for (std::size_t i = 0; i < xi.size(); ++i){
        I += wi[i] * xi[i];
    }
    return I;
}

// Main

// 1. Map the GLL points
// 2. Sample cos(x)
// 3. Apply D to get the differential at the nodes
// 4. Multiply by stretch factor

int main(){
    const double a{0.0};
    const double b{M_PI/2};

    std::ofstream file("convergence.csv");
    file.precision(15);
    file << std::scientific;
    file << "Q,I,E\n";

    for (int Q = 2; Q <= 8; ++Q){
        // Xi
        vector xi{};
        getGLL(Q, xi);
        
        // Setting up diff matrix in quadrature domain
        vector L_Vec{ legendreVec(xi, Q) };
        matrix diffMatrix{ buildDiffMatrix(L_Vec, xi, Q) };

        // Mapping quadrature points to function domain
        vector mappedX{ map_points(xi, a, b) };

        // Sample function in function domain
        vector mappedU{ buildFx(mappedX, Q) };

        // Use differential matrix
        vector approxVec{ matrixVectorMultiply(diffMatrix, mappedU) };

        // Stretch answer
        double jacobian{ calcJacobian(a, b) };
        vector mappedVec{ buildUVec(Q, approxVec, jacobian, 1.0) };

        // Integration
        vector wi{ buildWeights(Q, L_Vec) };
        double I{ integrate(mappedVec, wi) * std::pow(jacobian, -1.0) * -1 };

        file << Q << "," << I << "," << (I - 1) << '\n';

        std::cout << "Q: " << Q << '\n';
        std::cout << "I: " << I << '\n';
        std::cout << "E: " << I - 1 << '\n';
        std::cout << '\n';
    }

    file.close();

    return 0;
}