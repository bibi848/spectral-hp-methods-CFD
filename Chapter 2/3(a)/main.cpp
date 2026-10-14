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

double jacobiPoly(int n, double xi){

    if (n == 0) return 1.0;
    if (n == 1) return 2*xi;

    double P_0{1.0};
    double P_1{2.0*xi};
    double P_2{};

    for (int i = 2; i <= n; ++i){
        P_2 = ((2*i + 1) * (i + 1) * xi * P_1 - i * (i + 1) * P_0) / (i * (i + 2));
        P_0 = P_1;
        P_1 = P_2;
    }
    return P_2;
}

double eq2_38_matching(double xi, int p, int P){
    if (p == 0){
        return (1 - xi) / 2;
    }
    else if (p == P){
        return (1 + xi) / 2;
    }
    else {
        return ((1 - xi) / 2) * ((1 + xi) / 2) * jacobiPoly(p-1, xi);
    }
}

matrix buildBasisTable(vector& xi, int P){
    long unsigned int Q = xi.size();
    matrix B(P+1, vector(Q));

    for (int p = 0; p <= P; ++p){
        for (int i = 0; i < Q; ++i){
            B[p][i] = eq2_38_matching(xi[i], p, P);
        }
    }
    return B;
}

matrix buildMassMatrix(vector& wi, matrix& B){
    long unsigned int nModes{B.size()};
    long unsigned int Q = wi.size();
    matrix M{nModes, vector(nModes, 0.0)};

    for (int i = 0; i < Q; ++i){
        for (int p = 0; p < nModes; ++p){
            for (int q = 0; q < nModes; ++q){
                M[p][q] += wi[i] * B[p][i] * B[q][i];
            }
        }
    }
    return M;
}

// Main

int main(){
    const double a{0.0};
    const double b{M_PI/2};
    const int Q{10};
    const int P{8};

    // Xi & Wi
    vector xi{};
    getGLL(Q, xi);
    vector L_Vec{ legendreVec(xi, Q) };
    vector wi{ buildWeights(Q, L_Vec) };

    matrix B{ buildBasisTable(xi, P) };
    matrix M{ buildMassMatrix(wi, B) };

    std::cout << M[0][0] << " " << M[0][8] << " " << M[1][1] << '\n';

    // printMatrix(M);

    return 0;
}