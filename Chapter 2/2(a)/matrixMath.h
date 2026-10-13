#ifndef MATRIXMATH_H
#define MATRIXMATH_H

#include <vector>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

void printMatrix(matrix& D);
void printVector(vector& u);
vector initialiseVector(int numRows);
matrix initialiseSquareMatrix(int N);
vector matrixVectorMultiply(matrix& D, vector& u);

#endif