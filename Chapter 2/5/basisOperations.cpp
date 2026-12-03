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
    double result{0.0};
    long unsigned int nodesSize{ nodes.size() };

    for (int k{0}; k < nodesSize; ++k)
    {
        double product_var{1.0};
        if (k == p)
        {
            continue;
        }
        else
        {
            for (int j{0}; j < nodesSize; ++j)
            {
                if (j == p || j == k)
                {
                    continue;
                }
                else
                {
                    product_var *= (xi - nodes[j]);
                }
            }
            result += product_var;
        }
    }

    double product_var{1.0};
    for (int j{0}; j < nodesSize; ++j)
    {
        if (j == p)
        {
            continue;
        }
        else
        {
            product_var *= (nodes[p] - nodes[j]);
        }
    }

    result /= product_var;

    return result;
}

matrix buildDerivativeTable(vector& xi, vector& nodes, int P)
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
