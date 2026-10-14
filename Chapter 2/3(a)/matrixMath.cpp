#include "matrixMath.h"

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

void printVector(vector& u){
    long unsigned int rows(u.size());

    for (int i = 0; i < rows; ++i){
        std::cout << "| " << u[i] << " |\n";
    }
}

vector initialiseVector(int numRows){
    vector newVector{};
    for (int i = 0; i < numRows; ++i){
        newVector.push_back(0.0);
    }
    return newVector;
}

matrix initialiseSquareMatrix(int N){
    matrix newMatrix{};
    vector rowFill{ initialiseVector(N) };

    for (int i = 0; i < N; ++i){
        newMatrix.push_back(rowFill);
    }
    return newMatrix;
}

// u' = Du operation
vector matrixVectorMultiply(matrix& D, vector& u){
    long unsigned int vecRows{u.size()};
    long unsigned int matRows{D.size()};

    vector newVector{initialiseVector(matRows)};

    for (int i = 0; i < matRows; ++i){
        for (int j = 0; j < vecRows; ++j){
            newVector[i] += D[i][j] * u[j];
        }
    }
    return newVector;
}

matrix buildDiffMatrix(vector& L_Vec, vector& xi, int Q){
    matrix newMatrix{ initialiseSquareMatrix(Q) };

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

vector buildUVec(int Q, vector& xi, double param1, int exponent){
    vector newVec{initialiseVector(Q)};

    for (int i = 0; i < Q; ++i){
        newVec[i] = param1 * std::pow(xi[i], exponent);
    }
    return newVec;
}

void compareVec(vector& v1, vector& v2){
    unsigned long int vecsize{ v1.size() };
    vector errorVec{};
    
    for (int i = 0; i < vecsize; ++i){
        errorVec.push_back(std::abs(v1[i] - v2[i]));
    }
    auto maxIt = std::max_element(errorVec.begin(), errorVec.end());
    std::cout << "Max value: " << *maxIt << '\n';
}