#include "spectralMath.hpp"

#include <vector>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

// Jacobian
double calcJacobian(double a, double b)
{
    return (b - a) / 2;
}

// Build Weights
vector buildWeights(int Q, vector& L_Vec)
{
    vector newVec(Q);

    for (int i = 0; i < Q; ++i){
        newVec[i] = (2.0) / (Q * (Q - 1) * L_Vec[i] * L_Vec[i]);
    }

    return newVec;
}

// Mapping points from real to quadrature
double chi(double xi, double a, double b)
{
    return 0.5 * (1 - xi) * a + 0.5 * (1 + xi) * b;
}

vector mapPoints(const vector& xi, const double a, const double b)
{
    vector mapped_points{};
    mapped_points.resize(xi.size());

    for (std::size_t i = 0; i < xi.size(); ++i){
        mapped_points[i] = chi(xi[i], a, b);
    }
    return mapped_points;
}

// Build Basis Table
double eq2_41_matching(double xi, int p, vector& nodes)
{
    double result = 1.0;
    long unsigned int nodesSize{ nodes.size() };

    for (int q = 0; q < nodesSize; ++q){
        if (q == p) continue;
        result *= (xi - nodes[q]) / (nodes[p] - nodes[q]);
    }
    return result;
}

matrix buildBasisTable(vector& xi, vector& nodes, int P)
{
    long unsigned int Q = xi.size();
    matrix B(P+1, vector(Q));

    for (int p = 0; p <= P; ++p){
        for (int i = 0; i < Q; ++i){
            B[p][i] = eq2_41_matching(xi[i], p, nodes);
        }
    }
    return B;
}

// Build Mass Matrix
matrix buildMassMatrix(vector& wi, matrix& B, bool scale=true, double jacobian=2.0)
{
    long unsigned int nModes{B.size()};
    long unsigned int Q = wi.size();
    matrix M{nModes, vector(nModes)};

    for (int i = 0; i < Q; ++i){
        for (int p = 0; p < nModes; ++p){
            for (int q = 0; q < nModes; ++q){
                M[p][q] += wi[i] * B[p][i] * B[q][i];
            }
        }
    }

    if (scale)
    {
        for (int i{0}; i < Q-1; ++i){
            for (int j{0}; j < Q-1; ++j){
                M[i][j] = M[i][j] * jacobian;
            }
        }
    }

    return M;
}


