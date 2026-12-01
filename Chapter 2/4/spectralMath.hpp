#ifndef SPECTRALMATH_HPP
#define SPECTRALMATH_HPP

#include <vector>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

double calcJacobian(double a, double b);
vector buildWeights(int Q, vector& xi);
vector mapPoints(const vector& xi, const double a, const double b);

matrix buildBasisTable(vector& xi, vector& nodes, int P);
matrix buildMassMatrix(vector& wi, matrix& B, bool scale, double jacobian);
vector buildForcingFunction(vector& wi, matrix& B, vector mapped_points, bool scale, double jacobian);
void remap4BCs(std::vector<std::vector<int>>& mapping_matrix);

matrix resizeMat(matrix& M, int k, int type=0);
vector resizeVec(vector& V, int k, int type);

#endif
