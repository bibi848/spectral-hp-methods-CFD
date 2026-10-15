#ifndef GLL_H
#define GLL_H

#include <vector>

using vector = std::vector<double>;

void getGLL(int Q, std::vector<double>& xi);
void zw_gll(double* z, int Q);
vector legendreVec(vector& xi, int Q);

#endif