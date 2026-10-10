#include "gll.h"
#include <cmath>

void getGLL(int Q, std::vector<double>& xi, std::vector<double>& wi){
    xi.resize(Q);
    wi.resize(Q);
    zw_gll(xi.data(), wi.data(), Q);
}

// Legendre polynomials via recursion
// L_0 = 1, L_1 = x
// (k+1) L_{k+1} = (2k+1) x L_{k} - k L_{k-1}
void legendre(int n, double x, double& L, double& dL, double& d2L){
    double Lm{1.0}, dLm{0.0}, d2Lm{0.0};
    double Lc{x}, dLc{1.0}, d2Lc{0.0};

    if (n==0) { 
        L = Lm; dL = dLm; d2L = d2Lm; 
        return;
    }

    for (int k = 1; k < n; ++k){
        double Ln   = ((2 * k + 1) * x * Lc - k * Lm) / (k + 1);
        double dLn  = dLm  + (2 * k + 1) * Lc;
        double d2Ln = d2Lm + (2 * k + 1) * dLc;

        Lm  = Lc; dLm = dLc; d2Lm = d2Lc;
        Lc = Ln; dLc = dLn; d2Lc = d2Ln;
    }
    L = Lc; dL = dLc; d2L = d2Lc;
}

void zw_gll(double* z, double * w, int Q){
    const int N = Q - 1;
    const double tol = 1e-15;
    const int maxIter = 100;

    z[0] = -1.0;
    z[N] = 1.0;

    for (int i = 1; i < N; ++i){

        // Initial guess
        double x = -std::cos(M_PI * i/N);

        for (int iter = 0; iter < maxIter; ++iter){
            double L{}, dL{}, d2L{};
            legendre(N, x, L, dL, d2L);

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

    for (int i = 0; i < Q; ++i){
        double L, dL, d2L;
        legendre(N, z[i], L, dL, d2L);
        w[i] = 2.0 / (Q * N * L * L);
    }
}