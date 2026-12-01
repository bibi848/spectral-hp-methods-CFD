// Set up and solve the global matrix problem, without explicitly imposing boundary conditions.
// For the projection problem in (3). Use N_el = 10 elements in the interval 0 < x < 10.
// Use P = 8 for each element. The forcing function is f(x) = sin(x).
// The RHS vector f can also be constructed from the elemental contributions f^(e) and
// assembled using A^(T) as shown in 2.3.1.3.

#include <vector>
#include <iostream>
#include <fstream>

#include "gll.hpp"
#include "matrixMath.hpp"
#include "spectralMath.hpp"

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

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
    const double a{0.0}, b{10.0};
    const double element_width{ (b - a) / N };

    // Info
    std::cout << "Multi-element Solver\n";
    std::cout << "Boundary Unknowns: " << boundary_unknowns << '\n';
    std::cout << "Interior Unknowns: " << interior_unknowns << '\n';
    std::cout << "Global Unknowns:   " << global_unknowns << '\n';
    std::cout << "Element Width:     " << element_width   << '\n';
    std::cout << '\n';

    // Build mapping array
    // Elements 0 and -1 are known so should be last.
    std::vector<std::vector<int>> mapping_matrix{build_mapping_matrix(N, P)};
    std::cout << "Mapping Matrix:\n";
    printMatrix(mapping_matrix);
    std::cout << '\n';

    // Remap for BCs
    std::vector<std::vector<int>> remapped_matrix{remap4BCs(mapping_matrix)};
    std::cout << "Remapped Matrix:\n";
    printMatrix(remapped_matrix);
    std::cout << '\n';


    // Calculate Jacobian
    // All elements have the same width
    double jacobian{calcJacobian(0.0, element_width)};
    std::cout << "Jacobian: " << jacobian << '\n';
    std::cout << '\n';

    // Nodes and Weights for Xi
    vector nodes{};
    getGLL(P+1, nodes);
    vector xi{};
    getGLL(Q, xi);
    vector wi{ buildWeights(Q, xi) };
    std::cout << "Weights:\n";
    printVector(wi);
    std::cout << '\n';

    // Build basis table
    matrix B{ buildBasisTable(xi, nodes, P) };
    std::cout << "Basis Table:\n";
    printMatrix(B);
    std::cout << '\n';

    // Build M^(e)
    bool scale{ true };
    matrix Me{ buildMassMatrix(wi, B, scale, jacobian) };
    std::cout << "Mass Matrix:\n";
    printMatrix(Me);
    std::cout << '\n';

    // Build M_G
    matrix MG(global_unknowns, vector(global_unknowns));
    vector FG(global_unknowns);

    // Element Loop
    for (int el_ID{0}; el_ID < N; ++el_ID)
    {
        // Find element's interval
        double x1{a + el_ID * element_width};
        double x2{x1 + element_width};

        // Map interval
        vector mapped_points{ mapPoints(xi, x1, x2) };

        // Build forcing function for the interval
        vector Fe{ buildForcingFunction(wi, B, mapped_points, scale, jacobian) };

        // Build MG & FG
        for (int p{0}; p < P+1; p++)
        {
            for(int q{0}; q < P+1; q++)
            {
                MG[mapping_matrix[el_ID][p]][mapping_matrix[el_ID][q]] += Me[p][q];
            }
            FG[mapping_matrix[el_ID][p]] += Fe[p];
        }
    }

    // Solve MG UG = FG
    matrix MG_1{ invertMatrix(MG) };
    vector UG{ matrixVectorMultiply(MG_1, FG) };

    std::cout << "U_G:\n";
    printVector(UG);
    std::cout << '\n';

    // Write UG to CSV, alongside the physical x location of each global node
    vector xG(global_unknowns);
    for (int el_ID{0}; el_ID < N; ++el_ID)
    {
        double x1{a + el_ID * element_width};
        double x2{x1 + element_width};
        for (int p{0}; p < P+1; ++p)
        {
            int k{ static_cast<int>(mapping_matrix[el_ID][p]) };
            xG[k] = 0.5 * (1 - nodes[p]) * x1 + 0.5 * (1 + nodes[p]) * x2;
        }
    }

    std::ofstream file("results.csv");
    file << "x,u\n";
    for (int k{0}; k < global_unknowns; ++k)
    {
        file << xG[k] << ',' << UG[k] << '\n';
    }

    return 0;
}

