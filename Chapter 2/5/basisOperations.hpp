#ifndef BASISOPERATIONS_H
#define BASISOPERATIONS_H

#include <vector>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

double eq2_41_matching(double xi, int p, vector& nodes);
matrix buildBasisTable(vector& xi, vector& nodes, int P);

matrix buildDerivativeTable(vector& xi, vector& nodes, int P);

#endif
