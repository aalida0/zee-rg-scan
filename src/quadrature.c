#include "zee.h"
/* The loop integrals here are analytic in ln x, and the nearest singularity is at distance pi. The trapezoidal rule
 * in u = ln[x/(1-x)] therefore converges like exp(-2 pi^2/h), and h = 0.5 is enough for double precision at any mass
 * ratio. */
double qx[NX], qy[NX], qw[NX];
void num_init(void) {
  const double h = 0.5;
  for (int i = 0; i < NX; i++) {
    double u = h * (i - NX / 2);
    qx[i] = 1 / (1 + exp(-u));
    qy[i] = 1 / (1 + exp(u));
    qw[i] = h * qx[i] * qy[i];
  }
}
