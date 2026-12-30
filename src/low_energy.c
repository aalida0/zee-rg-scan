#include "zee.h"
#include <gsl/gsl_integration.h>
/* S, T and U from Grimus et al. (arXiv:0711.4022 and 0802.4353). w1 = c^2 and w2 = s^2 are the doublet fractions of
 * the two charged states. */
#define NGL 48
static double gx[NGL], gw[NGL];
static void gl_init(void) {
  gsl_integration_glfixed_table *t = gsl_integration_glfixed_table_alloc(NGL);
  for (int i = 0; i < NGL; i++) gsl_integration_glfixed_point(0, 1, i, &gx[i], &gw[i], t);
  gsl_integration_glfixed_table_free(t);
}
static double Fm(double a, double b) {
  double t = (a - b) / b;
  return fabs(t) < 1e-4 ? b * t * t * (1 - t / 2) / 6 : 0.5 * (a + b) - a * b * lr(a, b);
}
static double xint(double q2, double a, double b, int p) { /* int X^p ln X - (q2 = 0) */
  double r = 0;
  for (int i = 0; i < NGL; i++) {
    double x = gx[i], X0 = a * x + b * (1 - x), X = X0 - q2 * x * (1 - x);
    r += gw[i] * (p ? X * log(X) - X0 * log(X0) : log(X / X0));
  }
  return r;
}
static double B22(double q2, double a, double b) { return -q2 / 12 - 0.5 * xint(q2, a, b, 1); }
static double B0(double q2, double a, double b) { return -xint(q2, a, b, 0); }
static void stu(const Model *z, Out *o) {
  double c2 = SQ(z->cba), s2 = 1 - c2, a[2] = {SQ(z->mc[0]), SQ(z->mc[1])}, w[2] = {SQ(z->c), SQ(z->s)};
  double h = SQ(z->m[0]), H = SQ(z->m[1]), A = SQ(z->m[2]), W = SQ(cfg.MW), Z = SQ(cfg.MZ), T = 0, S, SU = 0;
  for (int i = 0; i < 2; i++) T += w[i] * (c2 * Fm(a[i], h) + s2 * Fm(a[i], H) + Fm(a[i], A));
  T += -2 * w[0] * w[1] * Fm(a[0], a[1]) - c2 * Fm(h, A) - s2 * Fm(H, A) + 3 * c2 * (Fm(Z, H) - Fm(W, H) - Fm(Z, h) + Fm(W, h));
  S = s2 * B22(Z, H, A) + c2 * B22(Z, h, A) + c2 * (B22(Z, Z, H) - B22(Z, Z, h) - Z * B0(Z, Z, H) + Z * B0(Z, Z, h)) +
      2 * w[0] * w[1] * B22(Z, a[0], a[1]);
  for (int i = 0; i < 2; i++) {
    S += w[i] * (w[i] - 2) * B22(Z, a[i], a[i]);
    SU += w[i] * (B22(W, a[i], A) + s2 * B22(W, a[i], H) + c2 * B22(W, h, a[i]) - 2 * B22(W, a[i], a[i]));
  }
  SU += c2 * (B22(W, W, H) - B22(W, W, h) - W * B0(W, W, H) + W * B0(W, W, h));
  o->T = T / (16 * PI * PI * cfg.alpha_MZ * V * V);
  o->S = S / (PI * Z);
  o->U = SU / (PI * W) - o->S;
  /* chi2 with the 3x3 correlation matrix, inverse written out */
  double d[3] = {(o->S - cfg.S) / cfg.sS, (o->T - cfg.T) / cfg.sT, (o->U - cfg.U) / cfg.sU}, p = cfg.rST, q = cfg.rSU, r = cfg.rTU;
  double det = 1 + 2 * p * q * r - p * p - q * q - r * r;
  o->chi2_stu = ((1 - r * r) * d[0] * d[0] + (1 - q * q) * d[1] * d[1] + (1 - p * p) * d[2] * d[2] +
                 2 * ((q * r - p) * d[0] * d[1] + (p * r - q) * d[0] * d[2] + (p * q - r) * d[1] * d[2])) /
                det;
}

/* Lepton universality: the rate of l_j -> l_i nu nubar divided by the SM rate, with finite lepton masses. Singlet
 * exchange is V-A, doublet exchange is scalar, and the mixed term violates lepton number. */
static double rate_ratio(const Model *z, int j, int i) {
  double i1 = 1 / SQ(z->mc[0]), i2 = 1 / SQ(z->mc[1]), c = z->c, s = z->s, SD = c * c * i1 + s * s * i2, Sf = s * s * i1 + c * c * i2,
         SDf = s * c * (i1 - i2);
  double x = SQ(ML[i] / ML[j]), L = log(x), f = 1 - 8 * x + 8 * x * x * x - x * x * x * x - 12 * x * x * L,
         g = 1 + 9 * x - 9 * x * x - x * x * x + 6 * x * (1 + x) * L;
  double kv = Sf * M_SQRT2 / (8 * cfg.GF), ks = 1 / (2 * M_SQRT2 * cfg.GF), t = 0;
  for (int a = 0; a < 3; a++)
    for (int b = 0; b < 3; b++) {
      cplx v = (a == j && b == i) - kv * z->F[b][j] * conj(z->F[a][i]), S = -z->D[a][j] * conj(z->D[b][i]) * SD * ks;
      t += SQ(cabs(v)) * f + SQ(cabs(S)) * f / 4 + 2 * sqrt(x) * g * creal(v * conj(S)) +
           f / 4 * (SQ(cabs(z->D[a][j] * z->F[b][i])) + SQ(cabs(z->D[b][i] * z->F[a][j]))) * SQ(SDf * ks);
    }
  return t / f;
}
static void universality(const Model *z, Out *o) {
  double me = rate_ratio(z, MU, E_), te = rate_ratio(z, TAU, E_), tm = rate_ratio(z, TAU, MU);
  o->gtau_gmu = sqrt(te / me);
  o->gtau_ge = sqrt(tm / me);
  double a = (o->gtau_gmu - cfg.gtau_gmu) / cfg.s_gtau_gmu, b = (o->gtau_ge - cfg.gtau_ge) / cfg.s_gtau_ge, r = cfg.r_univ;
  o->chi2_univ = (a * a + b * b - 2 * r * a * b) / (1 - r * r);
}

/* B physics. The quarks couple to Phi1 only, so h_k+ couples to them with strength tb*UD[k]. */
static double f7(double y, double L) {
  return (y * (7 - 5 * y - 8 * y * y) / (24 * pow(y - 1, 3)) + y * y * (3 * y - 2) / (4 * pow(y - 1, 4)) * L) / 3 -
         (y * (3 - 5 * y) / (12 * SQ(y - 1)) + y * (3 * y - 2) / (6 * pow(y - 1, 3)) * L);
}
static double f8(double y, double L) {
  return (y * (2 + 5 * y - y * y) / (8 * pow(y - 1, 3)) - 3 * y * y / (4 * pow(y - 1, 4)) * L) / 3 -
         (y * (3 - y) / (4 * SQ(y - 1)) - y / (2 * pow(y - 1, 3)) * L);
}
static double near1(double (*f)(double, double), double y,
                    double f1) { /* the closed forms cancel near y = 1: parabola through 1-h, 1 (exact limit), 1+h there */
  const double h = 0.03;
  double t = (y - 1) / h;
  if (fabs(t) >= 1) return f(y, log(y));
  double a = f(1 - h, log(1 - h)), b = f(1 + h, log(1 + h));
  return f1 + t * (b - a) / 2 + t * t * (a + b - 2 * f1) / 2;
}
static double box(double T, double a, double b, double n0, double n1) { /* int_0^inf dt t (n0 + n1 t)/((t+T)^2 (t+a)(t+b)), t = T x/(1-x) */
  double r = 0;
  for (int i = 0; i < NX; i++) {
    double t = T * qx[i], y = qy[i];
    r += qw[i] * t * (n0 * y + n1 * t) / (T * (t + a * y) * (t + b * y));
  }
  return r;
}
static void bphysics(const Model *z, Out *o) {
  double T = SQ(cfg.mt_mt), W = SQ(cfg.MW), t2 = SQ(z->tb), C7 = 0, C8 = 0, x = T / W;
  double Sww = 1 + 9 / (1 - x) - 6 / SQ(1 - x) - 6 * x * x * log(x) / pow(1 - x, 3), dS = 0, kD = 0;
  for (int k = 0; k < 2; k++) {
    double w = SQ(z->UD[k]), M2 = SQ(z->mc[k]);
    C7 += t2 * w * near1(f7, T / M2, -5. / 144 + 7. / 36);
    C8 += t2 * w * near1(f8, T / M2, -1. / 48 + 1. / 6);
    dS += t2 * w * 2 * T * box(T, M2, W, 4 * W, 1); /* W-h+ box, hep-ph/9710245 */
    for (int l = 0; l < 2; l++) dS += t2 * t2 * w * SQ(z->UD[l]) * T * box(T, M2, SQ(z->mc[l]), 0, 1);
    kD += w / M2;
  }
  o->bsg = cfg.bsg_sm + cfg.bsg_c7 * C7 + cfg.bsg_c8 * C8;
  o->dmbs = 1 + dS / Sww;
  double B = SQ(cfg.m_B) * z->tb, kS = B * z->c * z->s * (1 / SQ(z->mc[0]) - 1 / SQ(z->mc[1])), n = V / (M_SQRT2 * ML[TAU]);
  o->btaunu = 0;
  for (int j = 0; j < 3; j++) o->btaunu += SQ(cabs((j == TAU) + B * kD * n * z->D[j][TAU])) + SQ(cabs(kS * n * z->F[j][TAU]));
}

/* h -> gamma gamma relative to the SM, and the LFV decays of h. */
static double fh(double t) {
  return t >= 1 ? SQ(asin(sqrt(1 / t))) : 0;
} /* t = 4 m^2/m_h^2; every state in the loop is heavier than m_h/2 */
double h_gammagamma(const Model *z) {
  double h2 = SQ(cfg.m_h), tW = 4 * SQ(cfg.MW) / h2, tt = 4 * SQ(cfg.m_t) / h2;
  double A1 = -2 - 3 * tW - 3 * tW * (2 - tW) * fh(tW), At = 4. / 3 * (2 * tt + 2 * tt * (1 - tt) * fh(tt)),
         a = z->sba * A1 + (z->sba - z->tb * z->cba) * At;
  for (int k = 0; k < 2; k++) {
    double t = 4 * SQ(z->mc[k]) / h2;
    a += z->g[0][k] * V * V / (2 * SQ(z->mc[k])) * (-t + t * t * fh(t));
  }
  return SQ(a / (A1 + At));
}
static void higgs(const Model *z, Out *o) {
  o->Rgg = h_gammagamma(z);
#define G(i, j) (cfg.m_h / (8 * PI) * SQ(z->cba) / 2 * (SQ(cabs(z->D[i][j])) + SQ(cabs(z->D[j][i]))))
  double em = G(0, 1), et = G(0, 2), mt = G(1, 2), w = cfg.Gamma_h + em + et + mt;
  o->h_mutau = mt / w;
  o->h_etau = et / w;
#undef G
}

/* Branching ratios of the charged scalars. */
static double kl(double a, double b, double c) { return fmax(a * a + b * b + c * c - 2 * (a * b + a * c + b * c), 0); }
static double toV(double m1, double m2, double mv, double g) {
  return m1 > m2 + mv ? g * g * pow(kl(m1 * m1, m2 * m2, mv * mv), 1.5) / (16 * PI * pow(m1, 3) * mv * mv) : 0;
}
static double tb_width(double m, double A) { /* t b on shell; below threshold t* b -> W b b over the top Breit-Wigner */
  double mt2 = SQ(cfg.m_t), k = 3 * cfg.GF * m * mt2 * A * A / (4 * M_SQRT2 * PI), W = SQ(cfg.MW), G = cfg.m_t * cfg.Gamma_t;
  if (m > cfg.m_t + cfg.m_b) return k * SQ(1 - mt2 / (m * m));
  double lo = SQ(cfg.MW + cfg.m_b), hi = SQ(m - cfg.m_b), r = 0;
  if (m - cfg.m_b <= cfg.MW + cfg.m_b) return 0;
  double a = atan((lo - mt2) / G), b = atan((hi - mt2) / G);
  for (int i = 0; i < NGL; i++) {
    double s = mt2 + G * tan(a + (b - a) * gx[i]), gt = cfg.GF * pow(s, 1.5) / (8 * PI * M_SQRT2) * SQ(1 - W / s) * (1 + 2 * W / s);
    r += gw[i] * (b - a) / G * sqrt(s) * gt * k * SQ(1 - s / (m * m));
  }
  return r / PI;
}
static double pair(double m, double a, double b, double g) {
  return m > a + b ? g * g * sqrt(kl(m * m, a * a, b * b)) / (16 * PI * pow(m, 3)) : 0;
}
/* Widths of the charged scalars and all other numbers that HiggsTools needs. */
void higgs_input(const Model *z, double Rgg, HiggsInput *x) {
  static const double mu[6] = {1.27, 1.27, .0022, .0022, .0022, 1.27}, md[6] = {.093, 4.18, .093, .0047, 4.18, .0047},
                      ckm[6] = {.973, .0411, .225, .974, .0038, .221};
  double g2 = 2 * cfg.MW / V, gZ = g2 / (2 * cfg.MW / cfg.MZ), cp[3] = {z->cba, z->sba, 1}, r = SQ(cfg.MW / cfg.m_t), c = z->c, s = z->s;
  memset(x, 0, sizeof *x);
  memcpy(x->m, z->m, sizeof x->m);
  memcpy(x->mc, z->mc, sizeof x->mc);
  x->kV[0] = z->sba;
  x->kV[1] = z->cba;
  x->kq[0] = z->sba - z->tb * z->cba;
  x->kq[1] = z->cba + z->tb * z->sba;
  x->tb = z->tb;
  x->kgam = sqrt(Rgg);
  for (int i = 0; i < 3; i++) {
    for (int l = 0; l < 2; l++) {
      cplx k = z->L[i][l + 1][l + 1] * V / ML[l + 1];
      x->kl[i][l][0] = creal(k);
      x->kl[i][l][1] = cimag(k);
    }
    for (int l = 0; l < 3; l++) {
      int a = l == 2, b = l ? 2 : 1;
      x->lfv[i][l] = z->m[i] / (8 * PI) * (SQ(cabs(z->L[i][a][b])) + SQ(cabs(z->L[i][b][a])));
    }
  }
  x->AZh = toV(z->m[2], z->m[0], cfg.MZ, gZ * z->cba);
  x->AZH = toV(z->m[2], z->m[1], cfg.MZ, gZ * z->sba);
  x->HZA = toV(z->m[1], z->m[2], cfg.MZ, gZ * z->sba);
  double a1 = z->sba, a2 = z->cba, b1 = z->cba, b2 = -z->sba, l345 = z->l3 + z->l4 + z->l5; /* h, H in the Higgs basis */
  x->Hhh = pair(z->m[1], z->m[0], z->m[0],
                V * (3 * z->lam1 * b1 * a1 * a1 + l345 * (b1 * a2 * a2 + 2 * a1 * a2 * b2) + 3 * z->l6 * (b2 * a1 * a1 + 2 * a1 * a2 * b1) +
                     3 * z->l7 * b2 * a2 * a2)) /
           2;
  x->HAA = pair(z->m[1], z->m[2], z->m[2], V * ((z->l3 + z->l4 - z->l5) * b1 + z->l7 * b2)) / 2;
  double g12[2];
  for (int i = 0; i < 2; i++) g12[i] = V * (s * c * (z->tri[i][1] - z->tri[i][0]) + z->tri[i][2] * (c * c - s * s));
  x->Hcc[0] = pair(z->m[1], z->mc[0], z->mc[0], V * z->g[1][0]);
  x->Hcc[1] = 2 * pair(z->m[1], z->mc[0], z->mc[1], g12[1]);
  x->Hcc[2] = pair(z->m[1], z->mc[1], z->mc[1], V * z->g[1][1]);
  for (int k = 0; k < 2; k++) {
    double m = z->mc[k], A = z->tb * z->UD[k];
    x->tb_w[k] = tb_width(m, A);
    x->ytb[k] = fabs(A);
    if (m < cfg.m_t - cfg.m_b) {
      double b = A * A * SQ(1 - SQ(m / cfg.m_t)) / (SQ(1 - r) * (1 + 2 * r));
      x->brt[k] = b / (1 + b);
    }
    for (int j = 0; j < 3; j++) {
      double n = 0;
      for (int i = 0; i < 3; i++) n += SQ(z->UD[k] * cabs(z->D[i][j])) + SQ(z->US[k] * cabs(z->F[i][j]));
      x->lnu[k][j] = m / (16 * PI) * n;
      x->toW[k][j] = toV(m, z->m[j], cfg.MW, g2 / 2 * z->UD[k] * cp[j]);
      if (j) x->toWhk[j][k] = 2 * toV(z->m[j], m, cfg.MW, g2 / 2 * cp[j] * z->UD[k]);
    }
    for (int q = 0; q < 6; q++)
      x->qq[k][q] = m > mu[q] + md[q] ? 3 * cfg.GF * m * A * A * SQ(ckm[q]) * (SQ(mu[q]) + SQ(md[q])) / (4 * M_SQRT2 * PI) *
                                            sqrt((1 - SQ((mu[q] + md[q]) / m)) * (1 - SQ((mu[q] - md[q]) / m)))
                                      : 0;
  }
  x->h2Zh1 = toV(z->mc[1], z->mc[0], cfg.MZ, gZ * c * s);
  for (int i = 0; i < 2; i++) x->h2h1[i] = pair(z->mc[1], z->mc[0], z->m[i], g12[i]);
}
static void charged_brs(const HiggsInput *x, double br[2][3]) {
  for (int k = 0; k < 2; k++) {
    double tot = x->tb_w[k];
    for (int j = 0; j < 3; j++) tot += x->lnu[k][j] + x->toW[k][j];
    for (int q = 0; q < 6; q++) tot += x->qq[k][q];
    if (k) tot += x->h2Zh1 + x->h2h1[0] + x->h2h1[1];
    for (int j = 0; j < 3; j++) br[k][j] = x->lnu[k][j] / tot;
  }
}
/* pp -> h_k+ h_k- against the slepton searches: recast of arXiv:2506.05258 with the 13 TeV cross sections of
 * arXiv:1310.2621 in fb. dy_margin is the largest ratio of the signal to its limit; 1 or more is excluded. It is set
 * to 2 if the tau window excludes the point. The recast ends at 500 GeV. Above that, a state with a leptonic
 * branching ratio of at most 5% is counted in dy_untested, and a state with a larger one is rejected (dy_margin = 3). */
static double linlog(double m, const double *x, const double *y, int n) {
  int i = 0;
  while (i < n - 2 && m > x[i + 1]) i++;
  return exp(log(y[i]) + (m - x[i]) / (x[i + 1] - x[i]) * log(y[i + 1] / y[i]));
}
static void slepton(const Model *z, const double br[2][3], Out *o) {
  static const double M[9] = {100, 150, 200, 250, 300, 350, 400, 450, 500},
                      SL[9] = {270.79, 63.34, 21.81, 9.21, 4.43, 2.33, 1.31, .77, .47},
                      SR[9] = {96.51, 23.32, 8.15, 3.47, 1.68, .89, .50, .30, .18};
  static const double kE = .85, A[6] = {93.5, 120, 125, 185, 255, 450}, Wt[6] = {1, .25, 1.85 / 16, 1.85 / 16, .25, 1};
  o->dy_margin = o->dy_untested = 0;
  for (int k = 0; k < 2; k++) {
    double m = z->mc[k], d = SQ(z->UD[k]), e = br[k][0], u = br[k][1], t = br[k][2];
    if (m > 500) {
      if (e + u + t <= .05)
        o->dy_untested++;
      else
        o->dy_margin = 3;
      continue;
    }
    double r = linlog(m, M, SR, 9), w = (u * u + kE * e * e) * ((1 - d) * r + d * linlog(m, M, SL, 9)) / r;
    if (m >= A[0]) o->dy_margin = fmax(o->dy_margin, w / linlog(m, A, Wt, 6));
    if (m >= 100 && m <= 350 && t * t > .5) o->dy_margin = fmax(o->dy_margin, 2);
  }
}

void lowenergy(const Model *z, Out *o) {
  static int init;
  if (!init) {
    gl_init();
    init = 1;
  }
  double br[2][3];
  HiggsInput x;
  stu(z, o);
  universality(z, o);
  bphysics(z, o);
  higgs(z, o);
  higgs_input(z, o->Rgg, &x);
  charged_brs(&x, br);
  slepton(z, br, o);
  o->BR1_e = br[0][0];
  o->BR1_mu = br[0][1];
  o->BR1_tau = br[0][2];
  o->BR2_e = br[1][0];
  o->BR2_mu = br[1][1];
  o->BR2_tau = br[1][2];
}
