#include "consistency_scale.h"
/* Looks for a tree-level minimum deeper than the electroweak one, with BFGS from the starting points of Sec. 4.4.
 * Fields are in units of v. */
#define N 10
typedef struct {
  double q[11], m11, m22, m12, mh2, mu;
} Pot;
static double grad(const Pot *P, const double *p, double *g) {
  const double *l = P->q, r = M_SQRT1_2;
  cplx a = r * (p[0] + I * p[1]), b = r * (p[2] + I * p[3]), c = r * (p[4] + I * p[5]), d = r * (p[6] + I * p[7]),
       h = r * (p[8] + I * p[9]);
  double x = creal(a * conj(a) + b * conj(b)), y = creal(c * conj(c) + d * conj(d)), s = creal(h * conj(h));
  cplx z = conj(a) * c + conj(b) * d, E = a * d - b * c;
  double Vx = P->m11 + l[L1] * x + l[L3] * y + 2 * l[L6] * creal(z) + l[L8] * s,
         Vy = P->m22 + l[L2] * y + l[L3] * x + 2 * l[L7] * creal(z) + l[L9] * s,
         Vs = P->mh2 + l[L8] * x + l[L9] * y + 2 * l[L10] * creal(z) + 2 * l[LH] * s;
  cplx Vz = -P->m12 + l[L4] * conj(z) + l[L5] * z + l[L6] * x + l[L7] * y + l[L10] * s, m = P->mu * h;
  cplx w[5] = {Vx * a + Vz * c + m * conj(d), Vx * b + Vz * d - m * conj(c), Vy * c + conj(Vz) * a - m * conj(b),
               Vy * d + conj(Vz) * b + m * conj(a), Vs * h + P->mu * E};
  for (int i = 0; i < 5; i++) {
    g[2 * i] = M_SQRT2 * creal(w[i]);
    g[2 * i + 1] = M_SQRT2 * cimag(w[i]);
  }
  return P->m11 * x + P->m22 * y - 2 * P->m12 * creal(z) + P->mh2 * s + 2 * P->mu * creal(E * conj(h)) + .5 * l[L1] * x * x +
         .5 * l[L2] * y * y + l[L3] * x * y + l[L4] * creal(z * conj(z)) + l[L5] * creal(z * z) + 2 * (l[L6] * x + l[L7] * y) * creal(z) +
         s * (l[L8] * x + l[L9] * y + 2 * l[L10] * creal(z)) + l[LH] * s * s;
}
static double dot(const double *a, const double *b) {
  double s = 0;
  for (int i = 0; i < N; i++) s += a[i] * b[i];
  return s;
}
static int bfgs(const Pot *P, double *x, double *f, double stop) { /* 1: stationary point, or below stop */
  double g[N], H[N][N], y[N], s[N], p[N], u[N], xn[N], gn[N];
  *f = grad(P, x, g);
  int fresh = 1;
  for (int it = 0; it < 400; it++) {
    if (!isfinite(*f)) return 0;
    if (*f < stop) return 1;
    double gm = 0;
    for (int i = 0; i < N; i++) gm = fmax(gm, fabs(g[i]));
    if (gm < 1e-7) return 1;
    if (fresh) {
      double n = fmin(1, 1 / sqrt(dot(g, g)));
      for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) H[i][j] = i == j ? n : 0;
    }
    for (int i = 0; i < N; i++) p[i] = -dot(H[i], g);
    double sl = dot(p, g), t = 1, fn = 0;
    if (sl >= 0) {
      if (fresh) return gm < 1e-5;
      fresh = 1;
      continue;
    }
    int k = 0;
    for (; k < 40; k++) {
      for (int i = 0; i < N; i++) xn[i] = x[i] + t * p[i];
      fn = grad(P, xn, gn);
      if (fn <= *f + 1e-4 * t * sl) break;
      double c = -sl * t * t / (2 * (fn - *f - sl * t));
      t = isfinite(c) ? fmax(.1 * t, fmin(.5 * t, c)) : .1 * t;
    }
    if (k == 40) {
      if (fresh) return gm < 1e-5;
      fresh = 1;
      continue;
    }
    for (int i = 0; i < N; i++) {
      s[i] = xn[i] - x[i];
      y[i] = gn[i] - g[i];
    }
    double sy = dot(s, y);
    if (sy > 1e-14 * sqrt(dot(s, s) * dot(y, y))) {
      if (fresh) {
        double n = sy / dot(y, y);
        for (int i = 0; i < N; i++)
          for (int j = 0; j < N; j++) H[i][j] = i == j ? n : 0;
      }
      for (int i = 0; i < N; i++) u[i] = dot(H[i], y);
      double c = (1 + dot(y, u) / sy) / sy;
      for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) H[i][j] += c * s[i] * s[j] - (u[i] * s[j] + s[i] * u[j]) / sy;
      fresh = 0;
    }
    *f = fn;
    memcpy(x, xn, sizeof xn);
    memcpy(g, gn, sizeof gn);
  }
  return 0;
}
int vacuum(const Params *p, const Model *z) {
  static const double dir[9][N] = {{0, 0, 1},
                                   {[6] = 1},
                                   {[8] = 1},
                                   {[2] = 1, [4] = 1},
                                   {[2] = 1, [8] = 1},
                                   {[6] = 1, [8] = 1},
                                   {[0] = 1, [6] = 1},
                                   {[2] = 1, [6] = 1, [8] = 1},
                                   {[2] = 1, [6] = -1, [8] = 1}};
  Pot P;
  double q[NQ], v2 = V * V;
  quartics(p, z, q);
  memcpy(P.q, q, sizeof P.q);
  P.m11 = -.5 * q[L1];
  P.m22 = SQ(p->MHp) / v2 - .5 * q[L3];
  P.m12 = .5 * q[L6];
  P.mh2 = SQ(p->M33) / v2 - .5 * q[L8];
  P.mu = z->mu / V;
  double vew = -q[L1] / 8, stop = vew - 1e-6 * fmax(fabs(vew), 1e-3),
         c = sqrt(fmax(1e-3, fmin(fabs(q[L1]), fmin(fabs(q[L2]), fabs(q[LH]))))),
         R[9] = {.5, 1, 3, p->MHp / V, p->M33 / V, fabs(z->mu) / V};
  for (int i = 0; i < 3; i++) R[6 + i] = R[3 + i] / c;
  int n = 0, ok = 0;
  unsigned long long rs = 1; /* the same 40 random starts at every point (splitmix64) */
  for (int k = 0; k < 81 + 40; k++) {
    double x[N], f, r;
    if (k < 81) {
      memcpy(x, dir[k / 9], sizeof x);
      r = fmax(R[k % 9], .3);
    } else {
      for (int i = 0; i < N + 1; i++) {
        unsigned long long w = (rs += 0x9e3779b97f4a7c15ull);
        w = (w ^ w >> 30) * 0xbf58476d1ce4e5b9ull;
        w = (w ^ w >> 27) * 0x94d049bb133111ebull;
        double t = ((w ^ w >> 31) >> 11) * 0x1p-53;
        if (i < N)
          x[i] = 2 * t - 1;
        else
          r = .1 * pow(300, t);
      }
    }
    double a = r / sqrt(dot(x, x));
    for (int i = 0; i < N; i++) x[i] *= a;
    n++;
    ok += bfgs(&P, x, &f, stop);
    if (f < stop) return 0;
  }
  return 2 * ok >= n ? 1 : -1;
}
