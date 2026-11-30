#ifndef SPECTRALMATH_HPP
#define SPECTRALMATH_HPP

#include <vector>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

double calcJacobian(double a, double b);
vector buildWeights(int Q, vector& L_Vec);
vector mapPoints(const vector& xi, const double a, const double b);

matrix buildBasisTable(vector& xi, vector& nodes, int P);
matrix buildMassMatrix(vector& wi, matrix& B, bool scale, double jacobian);

#endif

