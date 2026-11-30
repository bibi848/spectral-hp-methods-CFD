// Set up and solve the global matrix problem, without explicitly imposing boundary conditions.
// For the projection problem in (3). Use N_el = 10 elements in the interval 0 < x < 10.
// Use P = 8 for each element. The forcing function is f(x) = sin(x).
// The RHS vector f can also be constructed from the elemental contributions f^(e) and
// assembled using A^(T) as shown in 2.3.1.3.

#include <cmath>
#include <vector>
#include <iostream>

#include "gll.hpp"
#include "matrixMath.hpp"
#include "spectralMath.hpp"

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

double f(double x)
{
    return std::sin(x);
}

int main()
{
    // Elements and Unknowns
    const int N{2};
    const int P{2};
    const int Q{P+2};
    const int boundary_unknowns{N+1};
    const int interior_unknowns{N * (P-1)};
    const int global_unknowns{boundary_unknowns + interior_unknowns};

    // Intervals
    const double a{0.0}, b{2.0};
    const double element_width{ (b - a) / N };

    // Info
    std::cout << "Multi-element Solver\n";
    std::cout << "Boundary Unknowns: " << boundary_unknowns << '\n';
    std::cout << "Interior Unknowns: " << interior_unknowns << '\n';
    std::cout << "Global Unknowns:   " << global_unknowns << '\n';
    std::cout << "Element Width:     " << element_width   << '\n';
    std::cout << '\n';

    // Build mapping array
    matrix mapping_matrix{build_mapping_matrix(N, P)};
    std::cout << "Mapping Matrix:\n";
    printMatrix(mapping_matrix);

    // Calculate Jacobian
    // All elements have the same width
    double jacobian{calcJacobian(0.0, element_width)};

    // Nodes and Weights for Xi
    vector nodes{};
    getGLL(P+1, nodes);
    vector xi{};
    getGLL(Q, xi);

    // Could remove legendreVec and put xi directly into build weights.
    vector L_vec{ legendreVec(xi, Q) };
    vector wi{ buildWeights(Q, L_vec) };

    // Map Quadrature Points
    // Need to do per element not global!
    vector mapped_points{ mapPoints(xi, a, b) };

    // Build basis table
    matrix B{ buildBasisTable(xi, nodes, P) };

    // Build M^(e)
    bool scale{ true };
    matrix Me{ buildMassMatrix(wi, B, scale, jacobian) };


    return 0;
}

