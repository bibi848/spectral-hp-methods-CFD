#include "matrixMath.hpp"

#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

void printMatrix(matrix& D){
    long unsigned int rows{D.size()};
    long unsigned int columns{D[0].size()};

    for (int i = 0; i < rows; ++i){
        std::cout << "| ";
        for (int j = 0; j < columns; ++j){
            std::cout << D[i][j] << " ";
        }
        std::cout << "|\n";
    }
}

void printMatrix(std::vector<std::vector<int>>& D){
    long unsigned int rows{D.size()};
    long unsigned int columns{D[0].size()};

    for (int i = 0; i < rows; ++i){
        std::cout << "| ";
        for (int j = 0; j < columns; ++j){
            std::cout << D[i][j] << " ";
        }
        std::cout << "|\n";
    }
}

void printVector(vector& u){
    long unsigned int rows(u.size());

    for (int i = 0; i < rows; ++i){
        std::cout << "| " << u[i] << " |\n";
    }
}

void printVector(std::vector<int>& u)
{
    long unsigned int rows(u.size());

    for (int i = 0; i < rows; ++i){
        std::cout << "| " << u[i] << " |\n";
    }
}

// u' = Du operation
vector matrixVectorMultiply(matrix& D, vector& u){
    long unsigned int vecRows{u.size()};
    long unsigned int matRows{D.size()};

    vector newVector(matRows);

    for (int i = 0; i < matRows; ++i){
        for (int j = 0; j < vecRows; ++j){
            newVector[i] += D[i][j] * u[j];
        }
    }
    return newVector;
}

matrix buildDiffMatrix(vector& L_Vec, vector& xi, int Q){
    matrix newMatrix(Q, vector(Q));

    for (int i = 0; i < Q; ++i){
        for (int j = 0; j < Q; ++j){
            if (i != j){
                newMatrix[i][j] = (L_Vec[i]) / ((L_Vec[j]) * (xi[i] - xi[j]));
            }
            else if ((i == j) && (i == 0)){
                newMatrix[i][j] = -1 * Q * (Q - 1.0) / 4.0;
            }
            else if ((i ==j) && (i == (Q - 1))){
                newMatrix[i][j] = Q * (Q - 1.0) / 4.0;
            }
            else {
                newMatrix[i][j] = 0.0;
            }
        }
    }
    return newMatrix;
}

void checkDiffMatrix(const matrix& D, int Q, double tol = 1e-10){
    bool ok = true;

    for (int i = 0; i < Q; ++i) {
        double rowSum = 0.0;
        for (int j = 0; j < Q; ++j) {
            rowSum += D[i][j];
        }
        if (std::abs(rowSum) > tol) {
            std::cout << "Row " << i << " failed: row sum = " << rowSum << '\n';
            ok = false;
        }
    }
    std::cout << (ok ? "Matrix passed\n" : "Matrix FAILED\n");
}

void compareVec(vector& v1, vector& v2){
    unsigned long int vecsize{ v1.size() };
    vector errorVec{};
    
    for (int i = 0; i < vecsize; ++i)
    {
        errorVec.push_back(std::abs(v1[i] - v2[i]));
    }
    auto maxIt = std::max_element(errorVec.begin(), errorVec.end());
    std::cout << "Max value: " << *maxIt << '\n';
}

matrix invertMatrix(const matrix& mat) {
    int n = mat.size();
    if (n == 0 || mat[0].size() != n) {
        throw std::invalid_argument("Matrix must be a non-empty square matrix.");
    }

    matrix a = mat;
    
    // Initialize the identity matrix for the inverse
    matrix inv(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        inv[i][i] = 1.0;
    }

    for (int i = 0; i < n; ++i) {
        int maxRow = i;
        for (int k = i + 1; k < n; ++k) {
            if (std::abs(a[k][i]) > std::abs(a[maxRow][i])) {
                maxRow = k;
            }
        }

        if (maxRow != i) {
            std::swap(a[i], a[maxRow]);
            std::swap(inv[i], inv[maxRow]);
        }

        // Check for singularity (zero pivot)
        if (std::abs(a[i][i]) < 1e-12) {
            throw std::runtime_error("Matrix is singular (or nearly singular) and cannot be inverted.");
        }

        double pivot = a[i][i];
        for (int j = 0; j < n; ++j) {
            a[i][j] /= pivot;
            inv[i][j] /= pivot;
        }

        for (int k = 0; k < n; ++k) {
            if (k != i) {
                double factor = a[k][i];
                for (int j = 0; j < n; ++j) {
                    a[k][j] -= factor * a[i][j];
                    inv[k][j] -= factor * inv[i][j];
                }
            }
        }
    }

    return inv;
}

// build mapping array
std::vector<std::vector<int>> build_mapping_matrix(int no_elements, int poly_order)
{
    std::vector<std::vector<int>> mapping_matrix(no_elements, std::vector<int>(poly_order+1));
    int shift{0};
    for (int el{0}; el < no_elements; el++)
    {
        for (int node{0}; node < (poly_order+1); node++)
        {
            mapping_matrix[el][node] = node + shift;
        }
        shift += poly_order;
    }
    return mapping_matrix;
}


// subtract two vectors
vector subVecs(vector& v1, vector& v2)
{
    vector newV(v1.size());
    for (long unsigned int i{0}; i < v1.size(); i++)
    {
        newV[i] = v1[i] - v2[i];
    }
    return newV;
}

// subtract two matrices
matrix subMat(matrix& m1, matrix& m2)
{
    matrix newM(m1.size(), vector(m1[0].size()));
    for (long unsigned int i{0}; i < m1.size(); i++)
    {
        for (long unsigned int j{0}; j < m1[0].size(); j++)
        {
            newM[i][j] = m1[i][j] - m2[i][j];
        }
    }
    return newM;
}

// add two matrices
matrix addMat(matrix& m1, matrix& m2)
{
    matrix newM(m1.size(), vector(m1[0].size()));
    for (long unsigned int i{0}; i < m1.size(); i++)
    {
        for (long unsigned int j{0}; j < m1[0].size(); j++)
        {
            newM[i][j] = m1[i][j] + m2[i][j];
        }
    }
    return newM;
}












