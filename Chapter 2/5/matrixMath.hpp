#ifndef MATRIXMATH_H
#define MATRIXMATH_H

#include <vector>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

void printMatrix(matrix& D);
void printMatrix(std::vector<std::vector<int>>& D);
void printVector(vector& u);
void printVector(std::vector<int>& u);

vector matrixVectorMultiply(matrix& D, vector& u);

matrix buildDiffMatrix(vector& L_Vec, vector& xi, int Q);
void checkDiffMatrix(const matrix& D, int Q, double tol);
vector buildUVec(int Q, vector& xi, double param1, int exponent);
void compareVec(vector& v1, vector& v2);

matrix invertMatrix(const matrix& mat);
std::vector<std::vector<int>> build_mapping_matrix(int no_elements, int poly_order);

vector subVecs(vector& v1, vector& v2);
matrix subMat(matrix& m1, matrix& m2);
matrix addMat(matrix& m1, matrix& m2);

#endif
