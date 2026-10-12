// Caculate integral of sin(x) from 0 to pi/2 (equals 1). 
// Calculate with 2 <= Q <= 8
// Plot error e = I - 1 versus Q on semi-log axes. 

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include "gll.h"

using vector = std::vector<double>;

// Function
double fx(double x){
    return sin(x);
}

double integrate(const vector& xi, const vector& wi){
    double I{0.0};
    for (std::size_t i = 0; i < xi.size(); ++i){
        I += wi[i] * fx(xi[i]);
    }
    return I;
}

double chi(double xi, double a, double b){
    return 0.5 * (1 - xi) * a + 0.5 * (1 + xi) * b;
}

vector map_points(const vector& xi, const double a, const double b){
    vector mapped_points{};
    mapped_points.resize(xi.size());

    for (std::size_t i = 0; i < xi.size(); ++i){
        mapped_points[i] = chi(xi[i], a, b);
    }
    return mapped_points;
}

void printVector(const vector& vec){
    for (std::size_t i = 0; i < vec.size(); ++i){
        std::cout << vec[i] << " ";
    }
    std::cout <<'\n';
}

int main(){
    constexpr double exact = 1.0;
    const double a{0};
    const double b{M_PI/2};

    std::ofstream file("convergence.csv");
    file.precision(15);
    file << std::scientific;
    file << "Q,I,E\n";

    for (int Q = 2; Q <= 8; ++Q){
        // Xi and Weights vectors
        vector xi{};
        vector wi{};
        getGLL(Q, xi, wi);

        vector mapped_points{map_points(xi, a, b)};
        // printVector(xi);
        // printVector(mapped_points);

        double I = integrate(mapped_points, wi);

        // Multiply by Jacobian
        I *= (b - a)/2.0;

        double error = I - exact;

        file << Q << "," << I << "," << error << '\n';

        std::cout << "Q = " << Q << ":\n";
        std::cout << "Integral: " << I << '\n';
        std::cout << "Error: " << error << '\n';
        std::cout << '\n';
    }

    file.close();

    return 0;
}