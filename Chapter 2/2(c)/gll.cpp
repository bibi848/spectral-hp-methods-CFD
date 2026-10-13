#include "gll.h"
#include "matrixMath.h"
#include <cmath>

using vector = std::vector<double>;

void getGLL(int Q, vector& xi){
    xi.resize(Q);
    zw_gll(xi.data(), Q);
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

void zw_gll(double* z, int Q){
    const int N = Q - 1;
    const double tol = 1e-15;
    const int maxIter = 100;

    z[0] = -1.0;
    z[N] = 1.0;

    for (int i = 1; i < N; ++i){

        // Initial guess
        double x = -std::cos(M_PI * i/N);

        for (int iter = 0; iter < maxIter; ++iter){

            double L   { legendreLoop(x, N) };
            double Lm1 { legendreLoop(x, N - 1) };

            double dL  { N * (Lm1 - x * L) / (1.0 - x * x) };
            double d2L { (2.0 * x * dL - N * (N + 1.0) * L) / (1.0 - x * x) };

            double f{dL};
            double fp{d2L};

            double s{0.0};

            for (int k = 1; k < i; ++k){
                s += 1.0 / (x - z[k]);
            }

            double dx{f / (fp - f * s)};
            x -= dx;

            if (std::fabs(dx) < tol){
                break;
            }
        }
        z[i] = x;
    }
}