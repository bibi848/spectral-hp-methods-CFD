#include <vector>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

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

// Build Derivative Basis
double basisDerivative(double xi, int p, vector& nodes)
{
    double result = 1.0;
    long unsigned int nodesSize{ nodes.size() };

    for (int q = 0; q < nodesSize; ++q){
        if (q == p) continue;
        result *= (xi - nodes[q]) / (nodes[p] - nodes[q]);
    }
    return result;
}
