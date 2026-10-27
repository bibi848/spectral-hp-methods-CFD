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
    return (b - a) / 2;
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

double eq2_41_matching(double xi, int p, vector& nodes){
    double result = 1.0;
    long unsigned int nodesSize{ nodes.size() };

    for (int q = 0; q < nodesSize; ++q){
        if (q == p) continue;
        result *= (xi - nodes[q]) / (nodes[p] - nodes[q]);
    }
    return result;
}

matrix buildBasisTable(vector& xi, vector& nodes, int P){
    long unsigned int Q = xi.size();
    matrix B(P+1, vector(Q));

    for (int p = 0; p <= P; ++p){
        for (int i = 0; i < Q; ++i){
            B[p][i] = eq2_41_matching(xi[i], p, nodes);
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

vector buildF(vector& wi, matrix& B, vector& xi){
    long unsigned int size{ B.size() };
    long unsigned int xisize( xi.size() );
    vector newVec{ initialiseVector(size) };

    for (int p = 0; p < size; ++p){
        for (int i = 0; i < xisize; ++i){
            newVec[p] += wi[i] * B[p][i] * std::pow(xi[i], 7);
        }
    }
    return newVec;
}

// Main

int main(){
    const int P{8};
    const int Q{10};

    const double a{2.0};
    const double b{5.0};

    const double gL{std::pow(a, 7)};
    const double gR{std::pow(b, 7)};

    // Nodes for Hp
    vector nodes{};
    getGLL(P+1, nodes);

    // Nodes and Weights for xi
    vector xi{};
    getGLL(Q, xi);
    vector L_Vec{ legendreVec(xi, Q) };
    vector wi{ buildWeights(Q, L_Vec) };

    // Map quadrature points
    vector mappedX{ map_points(xi, a, b) };

    // Jacobian
    double J{ calcJacobian(a, b) };

    // Build basis table
    matrix B{ buildBasisTable(xi, nodes, P) };

    // Build f vector
    vector vecF{ buildF(wi, B, mappedX) };
    for (int i{0}; i < Q-1; ++i){
        vecF[i] = J * vecF[i];
    }

    // Build mass matrix
    matrix M{ buildMassMatrix(wi, B) };
    for (int i{0}; i < Q-1; ++i){
        for (int j{0}; j < Q-1; ++j){
            M[i][j] = M[i][j] * J;
        }
    }

    // Build reduced matrix
    matrix Mii{ initialiseSquareMatrix(P-1) };
    for (int r{0}; r < (P-1); ++r){
        for (int c{0}; c < (P-1); ++c){
            Mii[r][c] = M[r+1][c+1];
        }
    }

    // Build modified RHS
    vector fH{ initialiseVector(P-1) };
    for (int r{0}; r < (P-1); ++r){
        fH[r] = vecF[r+1] - M[r+1][0] * gL - M[r+1][P] * gR;
    }

    // Invert Mii
    Mii = invertMatrix(Mii);
    vector uii{ matrixVectorMultiply(Mii, fH)};

    // Rebuild coefficient vector
    vector coefVec{ initialiseVector(P+1) };
    coefVec[0] = gL;
    coefVec[P] = gR;

    for (int p{1}; p < P; ++p){
        coefVec[p] = uii[p-1];
    }

    // Rebuild u delta
    vector u_del{ initialiseVector(Q) };
    for (int i = 0; i < Q; ++i){
        for (int p = 0; p < (P+1); ++p){
            u_del[i] += coefVec[p] * B[p][i];
        }
    }

    // Truth data
    vector u_tru{ initialiseVector(Q) };
    for(int i = 0; i < Q; ++i){
        u_tru[i] += std::pow(mappedX[i], 7);
    }
    
    compareVec(u_del, u_tru);

    return 0;
}