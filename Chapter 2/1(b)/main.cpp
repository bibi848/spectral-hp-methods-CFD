// Integrate x^6 from [-1, 2]. The exact value is 129/7.

#include <iostream>
#include <vector>
#include <cmath>
#include "gll.h"

using vector = std::vector<double>;

// Function
double fx(double vals){
    return std::pow(vals, 6);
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
    constexpr double exact = 129.0 / 7.0;
    const double a{-1.0};
    const double b{2.0};

    for (int Q = 4; Q <= 6; ++Q){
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

        std::cout << "Q = " << Q << ":\n";
        std::cout << "Integral: " << I << '\n';
        std::cout << "Error: " << error << '\n';
        std::cout << '\n';
    }

    return 0;
}