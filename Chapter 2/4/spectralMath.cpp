#include "spectralMath.hpp"
#include "gll.hpp"
#include "matrixMath.hpp"

#include <vector>
#include <cmath>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

// Jacobian
double calcJacobian(double a, double b)
{
    return (b - a) / 2;
}

// Build Weights
vector buildWeights(int Q, vector& xi)
{
    vector L_Vec{ legendreVec(xi, Q)};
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
    long unsigned int Q{wi.size()};
    matrix M{nModes, vector(nModes)};

    for (long unsigned int i = 0; i < Q; ++i){
        for (long unsigned int p = 0; p < nModes; ++p){
            for (long unsigned int q = 0; q < nModes; ++q){
                M[p][q] += wi[i] * B[p][i] * B[q][i];
            }
        }
    }

    if (scale)
    {
        for (long unsigned int i{0}; i < nModes; ++i){
            for (long unsigned int j{0}; j < nModes; ++j){
                M[i][j] = M[i][j] * jacobian;
            }
        }
    }

    return M;
}

// Build Forcing Function
double f(double x)
{
    return std::sin(x); // This is purely for this exercise
}

vector buildForcingFunction(vector& wi, matrix& B, vector mapped_points,
                            bool scale=true, double jacobian=2.0)
{
    long unsigned int nModes{ B.size() };
    long unsigned int nQuads{ mapped_points.size() };
    vector Fe(nModes);

    for (long unsigned int p{0}; p < nModes; ++p)
    {
        for (long unsigned int i{0}; i < nQuads; ++i)
        {
            Fe[p] += wi[i] * B[p][i] * f(mapped_points[i]);
        }
    }

    if (scale)
    {
        for (long unsigned int p{0}; p < nModes; ++p)
        {
            Fe[p] *= jacobian;
        }
    }

    return Fe;
}

// Remap mapping matrix for boundary conditions
void remap4BCs(std::vector<std::vector<int>>& mapping_matrix)
{
    long unsigned int nEls{ mapping_matrix.size() };
    long unsigned int P{ mapping_matrix[0].size() };

    int first_node{ mapping_matrix[0][0] };
    int last_node{ mapping_matrix[nEls-1][P-1] };

    for (long unsigned int el{0}; el < nEls; el++)
    {
        for (long unsigned int p{0}; p < P; p++)
        {
            if (mapping_matrix[el][p] == first_node)
            {
                mapping_matrix[el][p] = last_node - 1;
            }
            else if (mapping_matrix[el][p] == last_node)
            {
                continue;
            }
            else
            {
                mapping_matrix[el][p] -= 1;
            }
        }
    }
}

// Resize matrix / vector
// type 0: remove last k rows
// type 1: remove last k columns
// type 2: remove first k rows
// type 3: remove first k columns
matrix resizeMat(matrix& M, int k, int type)
{
    if (type == 0)
    {
        matrix newM(M.size()-k, vector(M[0].size()));
        for (int i{0}; i < (M.size()-k); i++)
        {
            for (int j{0}; j < (M[0].size()); j++)
            {
                newM[i][j] = M[i][j];
            }
        }
        return newM;
    }

    else if (type == 1)
    {
        matrix newM(M.size(), vector(M[0].size()-k));
        for (int i{0}; i < (M.size()); i++)
        {
            for (int j{0}; j < (M[0].size()-k); j++)
            {
                newM[i][j] = M[i][j];
            }
        }
        return newM;
    }

    else if (type == 2)
    {
        matrix newM(M.size()-k, vector(M[0].size()));
        for (int i{k}; i < (M.size()); i++)
        {
            for (int j{0}; j < (M[0].size()); j++)
            {
                newM[i-k][j] = M[i][j];
            }
        }
        return newM;
    }

    else if (type == 3)
    {
        matrix newM(M.size(), vector(M[0].size()-k));
        for (int i{0}; i < (M.size()); i++)
        {
            for (int j{k}; j < (M[0].size()); j++)
            {
                newM[i][j-k] = M[i][j];
            }
        }
        return newM;
    }

    else
    {
        return matrix (M.size(), vector(M[0].size()));
    }
}

// type 0: remove last k rows
// type 1: remove first k rows
vector resizeVec(vector& V, int k, int type)
{
    if (type == 0)
    {
        vector newV(V.size()-k);
        for (int i{0}; i < (V.size()-k); i++)
        {
            newV[i] = V[i];
        }
        return newV;
    }

    else if (type == 1)
    {
        vector newV(V.size()-k);
        for (int i{k}; i < (V.size()); i++)
        {
            newV[i-k] = V[i];
        }
        return newV;
    }

    else
    {
        return vector (V.size());
    }
}






