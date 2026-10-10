#ifndef GLL_H
#define GLL_H

#include <vector>

void getGLL(int Q, std::vector<double>& xi, std::vector<double>& wi);
void legendre(int n, double x, double& L, double& dL, double& d2L);
void zw_gll(double* z, double* w, int Q);

#endif