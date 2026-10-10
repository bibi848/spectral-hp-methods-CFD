#include <iostream>
#include <cmath>
#include <cstdio>
#include <vector>
#include "gll.h"

using vector = std::vector<double>;

// Function from question
double u(double xi){
    return std::pow(xi, 6);
}

void getGLL(int Q, vector& xi, vector& wi){
    xi.resize(Q);
    wi.resize(Q);
    zw_gll(xi.data(), wi.data(), Q);
}

double integrate(const vector& xi, const vector& wi){
    double I{0.0};
    for (std::size_t i = 0; i < xi.size(); ++i){
        I += wi[i] * u(xi[i]);
    }
    return I;
}

int main(){
    constexpr double exact = 2.0 / 7.0;

    for (int Q = 4; Q <= 6; ++Q){
        // Xi and Weights vectors
        vector xi{};
        vector wi{};
        getGLL(Q, xi, wi);

        double I = integrate(xi, wi);
        double error = I - exact;

    std::cout << "Q = " << Q << ":\n";
    std::cout << "Integral: " << I << '\n';
    std::cout << "Error: " << error << '\n';
    std::cout << '\n';
    }

    return 0;
}

