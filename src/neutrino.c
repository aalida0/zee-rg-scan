#include "zee.h"
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_complex_math.h>
/* NuFIT 7.0 (arXiv:2612.27390), tables with atmospheric data. The public tables are projections of the full
 * likelihood, so we combine them as in Sec. 3.1 of the paper: chi2 = 3D(s23, dm3l, delta) + [2D(s13,s23) - 1D(s23)] +
 * 2D(s12, log10 dm21) + [2D(s13,s12) - 1D(s13) - 1D(s12)]. They are relative to the global minimum, and the offset
 * between the orderings is counted once. Outside the tables we return 1e4. */
typedef struct {
  int n[3], dim;
  double *ax[3], *v;
} Table;
enum { T3, T1323, T12S, T1312, T13, T12, T23, NTAB };
static const char *tag[NTAB] = {"T23/DMA/DCP", "T13/T23", "T12/DMS", "T13/T12", "T13", "T12", "T23"};
static const int dim[NTAB] = {3, 2, 2, 2, 1, 1, 1};
static Table tab[2][NTAB];
static double off[2];

static void finish(Table *t, double *row, size_t n, const char *name) { /* rows of dim+1 numbers, last axis fastest, axes ascending */
  int d = t->dim;
  size_t step = 1;
  for (int k = d - 1; k >= 0; k--) {
    size_t m = 1;
    while (step * m < n && row[step * m * (d + 1) + k] > row[step * (m - 1) * (d + 1) + k]) m++;
    t->n[k] = m;
    t->ax[k] = malloc(m * sizeof(double));
    for (size_t i = 0; i < m; i++) t->ax[k][i] = row[step * i * (d + 1) + k];
    step *= m;
  }
  if (step != n || n < 2) die("NuFIT table %s is not a regular grid", name);
  t->v = malloc(n * sizeof(double));
  for (size_t i = 0; i < n; i++) t->v[i] = row[i * (d + 1) + d];
}
void nufit_load(const char *dir) {
  for (int o = 0; o < 2; o++) {
    char path[4096], line[256];
    snprintf(path, sizeof path, "%s/v70.release-TByes-%s.txt", dir, o == NO ? "NO" : "IO");
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open %s: download the NuFIT 7.0 tables (see README) or set ZEE_NUFIT to their folder", path);
    int cur = -1;
    size_t n = 0, cap = 0;
    double *row = NULL;
    for (;;) {
      char *ok = fgets(line, sizeof line, f);
      if (!ok || line[0] == '#') {
        if (cur >= 0 && n) {
          tab[o][cur].dim = dim[cur];
          finish(&tab[o][cur], row, n, tag[cur]);
          cur = -1;
        }
        if (!ok) break;
        char name[64];
        n = 0;
        if (sscanf(line, "# %63s", name) == 1 && line[1] == ' ')
          for (int k = 0; k < NTAB; k++)
            if (!strcmp(name, tag[k])) cur = k;
        continue;
      }
      if (cur < 0) continue;
      int d = dim[cur];
      char *s = line, *e;
      double x[4];
      int k = 0;
      for (; k <= d; k++) {
        x[k] = strtod(s, &e);
        if (e == s) break;
        s = e;
      }
      if (!k) continue;
      if (k != d + 1) die("NuFIT table %s: bad row", tag[cur]);
      if ((n + 1) * (d + 1) > cap) row = realloc(row, (cap = 2 * cap + 4096) * sizeof(double));
      memcpy(row + n * (d + 1), x, (d + 1) * sizeof(double));
      n++;
    }
    free(row);
    if (ferror(f)) die("cannot read %s", path);
    fclose(f);
    for (int k = 0; k < NTAB; k++)
      if (!tab[o][k].v) die("NuFIT table %s missing in %s", tag[k], path);
    const Table *t = &tab[o][T3];
    off[o] = INFINITY;
    for (long i = 0; i < (long)t->n[0] * t->n[1] * t->n[2]; i++) off[o] = fmin(off[o], t->v[i]);
  }
}
static double interp(const Table *t, const double *x) { /* multilinear; 1e4 outside */
  int i[3];
  double w[3], r = 0;
  for (int k = 0; k < t->dim; k++) {
    const double *a = t->ax[k];
    int lo = 0, hi = t->n[k] - 1;
    if (!(x[k] >= a[0] && x[k] <= a[hi])) return 1e4;
    while (hi - lo > 1) {
      int m = (lo + hi) / 2;
      if (a[m] <= x[k])
        lo = m;
      else
        hi = m;
    }
    i[k] = lo;
    w[k] = (x[k] - a[lo]) / (a[hi] - a[lo]);
  }
  for (int c = 0; c < 1 << t->dim; c++) {
    double f = 1;
    long j = 0;
    for (int k = 0; k < t->dim; k++) {
      int b = c >> k & 1;
      f *= b ? w[k] : 1 - w[k];
      j = j * t->n[k] + i[k] + b;
    }
    r += f * t->v[j];
  }
  return r;
}
#define NUFIT_R 4 /* the correlation terms are never below -NUFIT_R */
double nufit_chi2(int ord, double s12, double s13, double s23, double dm21, double dm3l, double delta) {
  const Table *t = tab[ord];
  double o = off[ord], d0 = t[T3].ax[2][0], ld = log10(dm21);
#define R(k, ...) (interp(&t[k], (double[]){__VA_ARGS__}) - o)
  delta = d0 + fmod(fmod(delta - d0, 360) + 360, 360);
  return o + R(T3, s23, dm3l * 1e3, delta) + R(T1323, s13, s23) - R(T23, s23) + R(T12S, s12, ld) + R(T1312, s13, s12) - R(T13, s13) -
         R(T12, s12);
#undef R
}
/* Draws oscillation parameters from exp(-dchi2/2), for dchi2 <= cut above the minimum of the ordering and inside the
 * box of the settings file. s12 with dm21, s23 with dm3l and delta, and s13 are drawn from their own projections. The
 * remaining correlations are then put in by rejection. */
void nufit_draw(int ord, double (*u)(void), double cut, double *s12, double *s13, double *s23, double *dm21, double *dm3l, double *delta) {
  const Table *t = tab[ord];
  double o = off[ord], a, b, c, r;
#define R(k, ...) (interp(&t[k], (double[]){__VA_ARGS__}) - o)
#define LIN(x) (cfg.x##_lo + (cfg.x##_hi - cfg.x##_lo) * u())
  do {
    do {
      *s12 = LIN(s12);
      *dm21 = LIN(dm21);
      a = R(T12S, *s12, log10(*dm21));
    } while (u() > exp(-.5 * a));
    do {
      *s23 = LIN(s23);
      *dm3l = LIN(dm3l) * (ord == NO ? 1 : -1);
      *delta = 360 * u();
      double d0 = t[T3].ax[2][0];
      b = R(T3, *s23, *dm3l * 1e3, d0 + fmod(*delta - d0 + 720, 360));
    } while (u() > exp(-.5 * b));
    do {
      *s13 = LIN(s13);
      c = R(T13, *s13);
    } while (u() > exp(-.5 * c));
    r = R(T1323, *s13, *s23) - R(T23, *s23) + R(T1312, *s13, *s12) - 2 * c - R(T12, *s12); /* total dchi2 = a + b + c + r */
    if (r < -NUFIT_R) die("nufit_draw: bound too small (%g)", r);
  } while (a + b + c + r > cut || u() > exp(-.5 * (r + NUFIT_R)));
#undef R
#undef LIN
}

/* One-loop neutrino mass matrix at leading order in m_l^2/m_h+^2, and the oscillation parameters from M = U* diag(m)
 * U^dagger. */
void mass_matrix(const Model *z, double unit, cplx M[3][3]) { /* leading order; unit = 1: GeV, 1e9: eV */
  double sb = z->tb * z->cb, k = V / (M_SQRT2 * sb), s2 = M_SQRT2 * V * z->mu / (SQ(z->mc[1]) - SQ(z->mc[0]));
  double A = s2 * z->tb / (8 * M_SQRT2 * PI * PI * V) * 2 * log(z->mc[1] / z->mc[0]);
  cplx X[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) X[i][j] = (i == j ? SQ(ML[i]) : 0) - k * ML[i] * z->Y[i][j];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      cplx t = 0;
      for (int l = 0; l < 3; l++) t += 0.5 * (z->F[i][l] * X[l][j] + z->F[j][l] * X[l][i]);
      M[i][j] = A * unit * t;
    }
}
void neutrino(const Model *z, int ord, Out *o) {
  cplx M[3][3];
  mass_matrix(z, 1e9, M);
  static __thread gsl_eigen_hermv_workspace *w;
  static __thread gsl_matrix_complex *H, *U;
  static __thread gsl_vector *e;
  if (!w) {
    w = gsl_eigen_hermv_alloc(3);
    H = gsl_matrix_complex_alloc(3, 3);
    U = gsl_matrix_complex_alloc(3, 3);
    e = gsl_vector_alloc(3);
  }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      cplx t = 0;
      for (int l = 0; l < 3; l++) t += conj(M[l][i]) * M[l][j];
      gsl_matrix_complex_set(H, i, j, gsl_complex_rect(creal(t), cimag(t)));
    }
  gsl_eigen_hermv(H, e, U, w);
  gsl_eigen_hermv_sort(e, U, GSL_EIGEN_SORT_VAL_ASC);
  int id[3] = {ord == NO ? 0 : 1, ord == NO ? 1 : 2, ord == NO ? 2 : 0};
  double m2[3];
  cplx u[3][3];
  for (int j = 0; j < 3; j++) {
    m2[j] = fmax(gsl_vector_get(e, id[j]), 0);
    for (int i = 0; i < 3; i++) {
      gsl_complex g = gsl_matrix_complex_get(U, i, id[j]);
      u[i][j] = GSL_REAL(g) + I * GSL_IMAG(g);
    }
  }
#define A2(z) SQ(cabs(z))
  double s13 = A2(u[0][2]), s12 = A2(u[0][1]) / (1 - s13), s23 = A2(u[1][2]) / (1 - s13), c13 = 1 - s13;
  double J = cimag(u[0][0] * u[1][1] * conj(u[0][1] * u[1][0])), n = sqrt(s12 * (1 - s12) * s23 * (1 - s23) * s13);
  double cd = (A2(u[1][0]) - s12 * (1 - s23) - (1 - s12) * s23 * s13) / (2 * n), sd = J / (n * c13);
  o->s12sq = s12;
  o->s13sq = s13;
  o->s23sq = s23;
  o->delta_deg = fmod(atan2(sd, fmax(-1, fmin(1, cd))) * 180 / PI + 360, 360);
  o->dm21 = m2[1] - m2[0];
  o->dm3l = m2[2] - (ord == NO ? m2[0] : m2[1]);
  o->sum_mnu = sqrt(m2[0]) + sqrt(m2[1]) + sqrt(m2[2]);
  o->m_ee = cabs(M[0][0]);
  o->m_beta = sqrt(A2(u[0][0]) * m2[0] + A2(u[0][1]) * m2[1] + A2(u[0][2]) * m2[2]);
  o->chi2_nu = nufit_chi2(ord, s12, s13, s23, o->dm21, o->dm3l, o->delta_deg);
}
