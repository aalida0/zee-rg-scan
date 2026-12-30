#include "zee.h"
#include <stdarg.h>
Config cfg;
double V, ML[3];

void die(const char *fmt, ...) {
  va_list a;
  va_start(a, fmt);
  fputs("zee: ", stderr);
  vfprintf(stderr, fmt, a);
  fputc('\n', stderr);
  va_end(a);
  exit(1);
}

void config_load(const char *path) {
#define X(n) {#n, &cfg.n, 0},
  static struct {
    const char *k;
    double *v;
    int seen;
  } K[] = {CONFIG(X)};
#undef X
  enum { N = sizeof K / sizeof *K };
  FILE *f = fopen(path, "r");
  char line[512], key[64], *e;
  double v;
  if (!f) die("cannot open config %s", path);
  while (fgets(line, sizeof line, f)) {
    if ((e = strchr(line, '#'))) *e = 0;
    int n = sscanf(line, " %63[A-Za-z0-9_] = %lf", key, &v);
    if (n <= 0) {
      if (strspn(line, " \t\r\n") != strlen(line)) die("%s: cannot read '%s'", path, line);
      continue;
    }
    int i = 0;
    while (i < N && strcmp(K[i].k, key)) i++;
    if (n != 2 || i == N || K[i].seen++) die("%s: bad, unknown or repeated key '%s'", path, key);
    *K[i].v = v;
  }
  fclose(f);
  for (int i = 0; i < N; i++)
    if (!K[i].seen) die("%s: missing key '%s'", path, K[i].k);
  V = cfg.v;
  ML[0] = cfg.m_e;
  ML[1] = cfg.m_mu;
  ML[2] = cfg.m_tau;
}

/* Spectrum, mixings and couplings, Sec. 2 of the paper. */
int model_build(const Params *p, Model *z) {
  double v2 = V * V, a = SQ(p->MHp), b = SQ(p->M33), mh2 = SQ(cfg.m_h);
  z->mu = p->u * M_SQRT2 * p->MHp * p->M33 / V;
  double d = sqrt(SQ(a - b) + 2 * v2 * SQ(z->mu)), m1sq = 0.5 * (a + b - d), m2sq = 0.5 * (a + b + d);
  double phi = atan2(a - m1sq, z->mu * V / M_SQRT2);
  double mA2 = a + 0.5 * v2 * (p->lam4 - p->lam5), M22 = mA2 + p->lam5 * v2, M12 = p->lam6 * v2, D22 = M22 - mh2;
  if (!(m1sq > 0 && mA2 > 0 && D22 > 1e-3 * v2)) return 0; /* the 125 GeV state must be the lighter, non-degenerate CP-even state */
  double r = -M12 / D22, M11 = mh2 + M12 * M12 / D22;
  z->sba = 1 / sqrt(1 + r * r);
  z->cba = r * z->sba;
  z->lam1 = M11 / v2;
  z->mh = cfg.m_h;
  z->m[0] = cfg.m_h;
  z->m[1] = sqrt(M11 + M22 - mh2);
  z->m[2] = sqrt(mA2);
  z->mc[0] = sqrt(m1sq);
  z->mc[1] = sqrt(m2sq);
  z->c = cos(phi);
  z->s = sin(phi);
  z->UD[0] = z->c;
  z->UD[1] = -z->s;
  z->US[0] = z->s;
  z->US[1] = z->c;
  z->tb = p->tb;
  z->cb = 1 / sqrt(1 + SQ(p->tb));
  z->l3 = p->lam3;
  z->l4 = p->lam4;
  z->l5 = p->lam5;
  z->l6 = p->lam6;
  z->l7 = p->lam7;
  z->l8 = p->lam8;
  z->l10 = p->lam10;
  for (int i = 0; i < 2; i++) { /* h: (sba, cba); H: (cba, -sba) */
    double q1 = i ? z->cba : z->sba, q2 = i ? -z->sba : z->cba, c = z->c, s = z->s;
    double HH = q1 * z->l3 + q2 * z->l7, hh = q1 * z->l8 + q2 * z->l10, Hh = -q1 * z->mu / (M_SQRT2 * V);
    z->tri[i][0] = HH;
    z->tri[i][1] = hh;
    z->tri[i][2] = Hh;
    z->g[i][0] = c * c * HH + s * s * hh + 2 * s * c * Hh;
    z->g[i][1] = s * s * HH + c * c * hh - 2 * s * c * Hh;
  }
  memset(z->F, 0, sizeof z->F);
  memset(z->Y, 0, sizeof z->Y);
  z->F[0][2] = 2 * p->f_et;
  z->F[1][2] = 2 * p->f_mt;
  z->F[2][0] = -z->F[0][2];
  z->F[2][1] = -z->F[1][2];
  z->Y[0][2] = p->Y_et;
  z->Y[2][2] = p->Y_tt_re + I * p->Y_tt_im;
  z->Y[2][1] = p->Y_tm_re + I * p->Y_tm_im;
  z->Y[2][0] = p->Y_te_re + I * p->Y_te_im;
  z->Y[1][2] = p->Y_mt_re + I * p->Y_mt_im;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      double mv = i == j ? ML[i] / V : 0;
      cplx D = conj(z->Y[j][i]) / z->cb - M_SQRT2 * z->tb * mv;
      z->D[i][j] = D;
      z->L[0][i][j] = z->sba * mv + z->cba * D / M_SQRT2;
      z->L[1][i][j] = z->cba * mv - z->sba * D / M_SQRT2;
      z->L[2][i][j] = I * D / M_SQRT2;
    }
  return 1;
}

/* Solves M = A (f X + X^T f^T), X = m^2 - k m Y2, for the Yukawa couplings of the texture. M_mumu r^2 - 2 M_emu r +
 * M_ee = 0 has two roots r = f_et/f_mt, chosen by branch = 0 or 1. The lepton phases are fixed so that f and Y_et are
 * real. e[7] holds relative corrections to the terms of X, in the order m_mu^2, m_tau^2, Y_tt, Y_te, Y_tm, Y_et,
 * Y_mt; NULL means none. */
int reconstruct(const cplx M[3][3], int branch, double y_et, const double *e, Params *p) {
  static const double none[7] = {0};
  if (!e) e = none;
  Model z;
  if (!model_build(p, &z)) return 0;
  double me = ML[0], mm = ML[1], mt = ML[2], sb = z.tb * z.cb, k = V / (M_SQRT2 * sb);
  double s2 = M_SQRT2 * V * z.mu / (SQ(z.mc[1]) - SQ(z.mc[0]));
  double A = s2 * z.tb / (8 * M_SQRT2 * PI * PI * V) * 2 * log(z.mc[1] / z.mc[0]);
  cplx q = csqrt(M[0][1] * M[0][1] - M[1][1] * M[0][0]), r = (M[0][1] + (branch ? -q : q)) / M[1][1];
  cplx b = (M[0][2] / r - M[1][2]) / (A * (mm * mm * (1 + e[0]) - me * me)), a = r * b;
  cplx Ytt = (mt * mt * (1 + e[1]) - M[0][2] / (A * a) - me * me) / (k * mt * (1 + e[2])),
       Yte = -M[0][0] / (2 * A * a * k * mt * (1 + e[3])), Ytm = -M[1][1] / (2 * A * b * k * mt * (1 + e[4]));
  double pa = carg(a), pb = carg(b); /* phi_e = -pa, phi_mu = -pb, phi_tau = 0 */
  cplx Ymt = (M[2][2] / (2 * A * k) - a * me * y_et * (1 + e[5]) * cexp(-I * pa)) / (b * mm * (1 + e[6]));
  Yte *= cexp(-I * pa);
  Ytm *= cexp(-I * pb);
  Ymt *= cexp(I * pb);
  p->f_et = cabs(a);
  p->f_mt = cabs(b);
  p->Y_et = y_et;
  p->Y_tt_re = creal(Ytt);
  p->Y_tt_im = cimag(Ytt);
  p->Y_tm_re = creal(Ytm);
  p->Y_tm_im = cimag(Ytm);
  p->Y_te_re = creal(Yte);
  p->Y_te_im = cimag(Yte);
  p->Y_mt_re = creal(Ymt);
  p->Y_mt_im = cimag(Ymt);
  return isfinite(p->f_et + p->f_mt + cabs(Ytt) + cabs(Ytm) + cabs(Yte) + cabs(Ymt));
}
