// Repeat (4) for the one-dimensional Helmholtz Problem.
// ∇^{2}u − λu = f

#include <vector>
#include <iostream>

#include "basisOperations.hpp"

using vector = std::vector<double>;

int main(){

    vector nodes{-1.0, 1.0};
    double test{ basisDerivative(0.3, 1, nodes)};

    std::cout << test << '\n';

    return 0;
}



