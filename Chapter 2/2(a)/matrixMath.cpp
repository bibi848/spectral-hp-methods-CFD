#include "matrixMath.h"
#include <vector>
#include <iostream>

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