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

matrix buildDiffMatrix(vector& L_Vec, vector& xi, int Q);
void checkDiffMatrix(const matrix& D, int Q, double tol);
vector buildUVec(int Q, vector& xi, double param1, int exponent);
void compareVec(vector& v1, vector& v2);

matrix invertMatrix(const matrix& mat);

#endif