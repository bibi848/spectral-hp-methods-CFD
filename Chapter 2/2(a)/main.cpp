#include <iostream>
#include <algorithm>
#include <vector>
#include <cmath>

#include "gll.h"
#include "matrixMath.h"

using vector = std::vector<double>;
using matrix = std::vector<std::vector<double>>;

// Function to differentiate
double u(double xi){
    return std::pow(xi, 7);
}

double legendreLoop(double xi, int Q){
    if (Q == 0) return 1.0;
    if (Q == 1) return xi;

    double Ln_1{ 1.0 };
    double Ln{ xi };
    double Ln1{};
    
    for (int n = 1; n < Q; ++n){
        Ln1 = ((2 * n + 1) * xi * Ln - n * Ln_1) / (n + 1);
        Ln_1 = Ln;
        Ln   = Ln1;
    }

    return Ln1;
}

vector legendreVec(vector& xi, int Q){
    vector newVector{ initialiseVector(Q) };
    for (int i = 0; i < Q; ++i){
        newVector[i] = legendreLoop(xi[i], (Q-1));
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

// Main
int main(){
    constexpr double exact = 1.0;
    const double a{0};
    const double b{M_PI/2};

    for (int Q = 7; Q <= 9; ++Q){
        // Xi and Weights vectors
        vector xi{};
        vector wi{};
        getGLL(Q, xi, wi);

        vector L_Vec{ legendreVec(xi, Q) };
        matrix diffMatrix{ buildDiffMatrix(L_Vec, xi, Q) };

        vector uVec{ buildUVec(Q, xi, 1.0, 7) };
        vector approxVec{ matrixVectorMultiply(diffMatrix, uVec) };
        vector ansVec{ buildUVec(Q, xi, 7.0, 6) };

        std::cout << Q << ":\n";
        compareVec(approxVec, ansVec);
    }

    return 0;
}