#include "consistency_scale.h"
/* One-loop matching at the scale Q (Sec. 4.5). We want the one-loop potential to have its minimum at (v, 0) and to
 * give the scalar masses and mixings of the input point. The unknowns are the mass parameters, mu and l1, l4, l5, l6.
 * The tree-level part is linear in them, so we iterate the loop part. Landau gauge, MS-bar, with scalars, W, Z and
 * top in the loops.
 *
 * Real fields: 0+i1 = H1+, 2+i3 = H1^0, 4+i5 = H2+, 6+i7 = H2^0, 8+i9 = h+ (times sqrt 2), with phi_2 = v in the
 * vacuum. Each mass state keeps the number of its main field: 2 is h, 6 is H, 7 is A, 4+i5 and 8+i9 are the charged
 * states, and 0, 1, 3 are the Goldstone bosons. */
#define N 10
enum { NE = 5, NP = 7 };
static const int ext[NE] = {2, 6, 7, 4, 8}, pr[NP][2] = {{0, 0}, {0, 1}, {1, 1}, {2, 2}, {3, 3}, {3, 4}, {4, 4}}; /* 22 26 66 77 44 48 88 */
typedef struct {
  short e, a, b, n;
  double c;
} Term;
static Term c3t[400], c4t[400];
static int n3, n4; /* d^3 V / (v or mu) and d^4 V contracted with couplings n (11: mu) */

static double poly(int n, const double *p) { /* coefficient of coupling n in the potential (real couplings) */
  cplx a = (p[0] + I * p[1]) / M_SQRT2, b = (p[2] + I * p[3]) / M_SQRT2, c = (p[4] + I * p[5]) / M_SQRT2, d = (p[6] + I * p[7]) / M_SQRT2,
       h = (p[8] + I * p[9]) / M_SQRT2, z = conj(a) * c + conj(b) * d;
  double x = creal(a * conj(a) + b * conj(b)), y = creal(c * conj(c) + d * conj(d)), s = creal(h * conj(h));
  switch (n) {
  case L1:
    return .5 * x * x;
  case L2:
    return .5 * y * y;
  case L3:
    return x * y;
  case L4:
    return creal(z * conj(z));
  case L5:
    return creal(z * z);
  case L6:
    return 2 * x * creal(z);
  case L7:
    return 2 * y * creal(z);
  case L8:
    return s * x;
  case L9:
    return s * y;
  case L10:
    return 2 * s * creal(z);
  case LH:
    return s * s;
  default:
    return 2 * creal((a * d - b * c) * conj(h));
  }
}
static double polar(int n, const int *i, int k) { /* k-th derivative along fields i of a homogeneous polynomial of degree k */
  double r = 0;
  for (int S = 1; S < 1 << k; S++) {
    double p[N] = {0};
    int m = 0;
    for (int j = 0; j < k; j++)
      if (S >> j & 1) {
        p[i[j]]++;
        m++;
      }
    r += ((k - m) & 1 ? -1 : 1) * poly(n, p);
  }
  return r;
}
__attribute__((constructor)) static void tensors(void) {
  for (int n = 0; n < 12; n++)
    for (int a = 0; a < N; a++)
      for (int b = 0; b < N; b++) {
        for (int e = 0; e < NE; e++) {
          int i[4] = {ext[e], a, b, 2};
          double c = polar(n, i, n == 11 ? 3 : 4);
          if (fabs(c) > 1e-9) c3t[n3++] = (Term){e, a, b, n, c};
        }
        if (n < 11)
          for (int e = 0; e < NP; e++) {
            int i[4] = {ext[pr[e][0]], ext[pr[e][1]], a, b};
            double c = polar(n, i, 4);
            if (fabs(c) > 1e-9) c4t[n4++] = (Term){e, a, b, n, c};
          }
      }
  if (n3 > 400 || n4 > 400) die("matching tables");
}
static void cubic(const double *q, double mu, const double O[N][N],
                  double C[NE][N][N]) { /* third derivatives at the vacuum, last two indices in the basis O */
  static __thread double F[NE][N][N], T[N][N];
  memset(F, 0, sizeof F);
  for (int k = 0; k < n3; k++) F[c3t[k].e][c3t[k].a][c3t[k].b] += c3t[k].c * (c3t[k].n == 11 ? mu : V * q[c3t[k].n]);
  for (int e = 0; e < NE; e++) {
    memset(T, 0, sizeof T);
    memset(C[e], 0, sizeof C[e]);
    for (int a = 0; a < N; a++)
      for (int b = 0; b < N; b++)
        if (F[e][a][b] != 0)
          for (int k = 0; k < N; k++) T[a][k] += F[e][a][b] * O[b][k];
    for (int a = 0; a < N; a++)
      for (int j = 0; j < N; j++)
        if (O[a][j] != 0)
          for (int k = 0; k < N; k++) C[e][j][k] += O[a][j] * T[a][k];
  }
}
static void jacobi(double *m, int n, double *w,
                   double *u) { /* eigenvalues w and eigenvectors (columns of u) of the symmetric n x n matrix m, n <= 3 */
  for (int i = 0; i < n * n; i++) u[i] = i % (n + 1) == 0;
  for (int sweep = 0; sweep < 30; sweep++) {
    double off = 0, dg = 0;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) *(i == j ? &dg : &off) += SQ(m[n * i + j]);
    if (off <= 1e-30 * dg) break;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++)
        if (m[n * p + q] != 0) {
          double th = (m[n * q + q] - m[n * p + p]) / (2 * m[n * p + q]), t = (th < 0 ? -1 : 1) / (fabs(th) + sqrt(th * th + 1)),
                 c = 1 / sqrt(t * t + 1), s = t * c;
          for (int k = 0; k < n; k++) {
            double a = m[n * k + p], b = m[n * k + q];
            m[n * k + p] = c * a - s * b;
            m[n * k + q] = s * a + c * b;
          }
          for (int k = 0; k < n; k++) {
            double a = m[n * p + k], b = m[n * q + k];
            m[n * p + k] = c * a - s * b;
            m[n * q + k] = s * a + c * b;
          }
          for (int k = 0; k < n; k++) {
            double a = u[n * k + p], b = u[n * k + q];
            u[n * k + p] = c * a - s * b;
            u[n * k + q] = s * a + c * b;
          }
        }
  }
  for (int i = 0; i < n; i++) w[i] = m[n * i + i];
}
/* f = x^2 (ln|x| - L - c), the logarithm regulated at x0; first and second derivative */
static double d1f(double x, double L, double c, double x0) {
  double r = x * x + x0 * x0;
  return x * (2 * (.5 * log(r) - L - c) + x * x / r);
}
static double d2f(double x, double L, double c, double x0) {
  double r = x * x + x0 * x0, y = x * x / r;
  return 2 * (.5 * log(r) - L - c) + 5 * y - 2 * y * y;
}

typedef struct {
  double m11, m22, m12, mh2, mu;
} Mass;
/* gradient (along phi_2, phi_6) and Hessian (pairs pr) of the one-loop potential at the vacuum */
static void potential(const double *q, const Mass *P, double L, const double g[4], double r, double t[2], double *h) {
  double O[N][N] = {{0}}, w[N], fp[N], G[N][N] = {{0}}, v2 = V * V, X0 = SQ(cfg.m_h), K = 1 / (64 * PI * PI);
  static __thread double C[NE][N][N];
  double A = P->m11 + .5 * q[L1] * v2, B = -P->m12 + .5 * q[L6] * v2, m[9], u[9], e[3];
  static const int bl[4][4] = {{2, 2, 6}, {2, 3, 7}, {3, 0, 4, 8}, {3, 1, 5, 9}};
  for (int b = 0; b < 4; b++) {
    int n = bl[b][0];
    const int *s = bl[b] + 1;
    double l = q[L3] + (b < 2 ? q[L4] + (b ? -q[L5] : q[L5]) : 0);
    if (b < 2) {
      m[0] = b ? A : A + q[L1] * v2;
      m[1] = m[2] = b ? B : B + q[L6] * v2;
      m[3] = P->m22 + .5 * v2 * l;
    } else {
      m[0] = A;
      m[1] = m[3] = B;
      m[2] = m[6] = 0;
      m[4] = P->m22 + .5 * v2 * l;
      m[5] = m[7] = -P->mu * V / M_SQRT2;
      m[8] = P->mh2 + .5 * v2 * q[L8];
    }
    if (b < 3) jacobi(m, n, e, u);
    for (int i = 0; i < n; i++) {
      w[s[i]] = e[i];
      for (int j = 0; j < n; j++) O[s[i]][s[j]] = u[n * i + j];
    }
  }
  for (int k = 0; k < N; k++) {
    fp[k] = d1f(w[k], L, 1.5, X0);
    for (int a = 0; a < N; a++)
      if (O[a][k] != 0)
        for (int b = 0; b < N; b++) G[a][b] += O[a][k] * O[b][k] * fp[k];
  }
  cubic(q, P->mu, O, C);
  for (int i = 0; i < 2; i++) {
    t[i] = 0;
    for (int k = 0; k < N; k++) t[i] += K * C[i][k][k] * fp[k];
  }
  double g2 = g[1] * g[1], z2 = g2 + g[0] * g[0], s2 = g[0] * g[0] / z2, mw = g2 * v2 / 4, mz = z2 * v2 / 4, y2 = g[3] * g[3],
         mt = .5 * y2 * v2;
  double fw = 3 * K * d1f(mw, L, 5. / 6, 1e-6), fz = 3 * K * d1f(mz, L, 5. / 6, 1e-6), ft = -12 * K * d1f(mt, L, 1.5, 1e-6),
         ftt = -12 * K * d2f(mt, L, 1.5, 1e-6);
  t[0] += fw * g2 * V + .5 * fz * z2 * V + ft * y2 * V;
  t[1] += ft * y2 * r * V;
  if (!h) return;
  for (int p = 0; p < NP; p++) h[p] = 0;
  for (int k = 0; k < n4; k++) h[c4t[k].e] += K * c4t[k].c * q[c4t[k].n] * G[c4t[k].a][c4t[k].b];
  for (int a = 0; a < N; a++)
    for (int b = 0; b < N; b++) {
      double x = w[a] - w[b], D = K * (fabs(x) < 1e-3 * (fabs(w[a]) + X0) ? d2f(.5 * (w[a] + w[b]), L, 1.5, X0) : (fp[a] - fp[b]) / x);
      for (int p = 0; p < NP; p++) h[p] += D * C[pr[p][0]][a][b] * C[pr[p][1]][a][b];
    }
  h[0] += fw * g2 + .5 * fz * z2 + 3 * K * (2 * d2f(mw, L, 5. / 6, 1e-6) * SQ(g2 * V / 2) + d2f(mz, L, 5. / 6, 1e-6) * SQ(z2 * V / 2)) +
          ft * y2 + ftt * y2 * y2 * v2;
  h[1] += r * (ft * y2 + ftt * y2 * y2 * v2);
  h[2] += fw * g2 + .5 * fz * z2 + r * r * (ft * y2 + ftt * y2 * y2 * v2);
  h[3] += fw * g2 + .5 * fz * z2 + ft * r * r * y2;
  h[4] += fw * g2 + 2 * fz * z2 * SQ(.5 - s2) + ft * r * r * y2;
  h[6] += 2 * fz * z2 * s2 * s2;
}

/* Real parts of the self-energies at momentum s: Martin, hep-ph/0312092, Eqs. (3.1)-(3.8). L = ln Q^2. */
static double A0(double x, double L) { return x > 0 ? x * (log(x) - L - 1) : 0; }
static double B0(double x, double y, double s, double L) { /* -Re int dt ln[(t x + (1-t) y - t(1-t) s)/Q^2] */
  double b = x - y - s, d = b * b - 4 * s * y, F;
  if (d < 0) {
    cplx a = (-b + I * sqrt(-d)) / (2 * s), c = 1 - a;
    F = 2 * (creal(c * clog(c) + a * clog(-a)) - 1);
  } else {
    double q = -.5 * (b + (b < 0 ? -1 : 1) * sqrt(d)), a[2] = {q / s, q != 0 ? y / q : 0};
    F = -2; /* stable roots of s t^2 + b t + y */
    for (int i = 0; i < 2; i++) {
      double u = 1 - a[i];
      if (u != 0) F += u * log(fabs(u));
      if (a[i] != 0) F += a[i] * log(fabs(a[i]));
    }
  }
  return L - log(fabs(s)) - F;
}
static double AV(double x, double L) { return 3 * A0(x, L) + 2 * x; }
static double BSVf(double x, double z, double s, double L) { return (x + z - s) * A0(z, L) - SQ(x - s) * B0(x, z, s, L); }
static double BSV(double x, double y, double s, double L) { /* scalar x, vector y */
  if (y == 0) return 3 * (x + s) * B0(0, x, s, L) + 3 * A0(x, L) - 2 * s;
  return (2 * x - y + 2 * s) * B0(x, y, s, L) + A0(x, L) - 2 * A0(y, L) + (BSVf(x, y, s, L) - BSVf(x, 0, s, L)) / y;
}
static double BVVg(double u, double v, double s, double L) {
  return u * A0(v, L) + v * A0(u, L) + (2 * s * (u + v) - u * u - v * v - s * s) * B0(u, v, s, L);
}
static double BVV(double x, double s, double L) {
  return -2.5 * B0(x, x, s, L) + 2 + .25 * (BVVg(x, x, s, L) - 2 * BVVg(0, x, s, L) + BVVg(0, 0, s, L)) / (x * x);
}

typedef struct {
  double c[NP], l[NP];
} Self; /* scalar loops: c + l ln Q^2, the same for all inputs of a point */
static void states(const Model *z, double w[N], double O[N][N]) {
  memset(O, 0, sizeof(double[N][N]));
  w[0] = w[1] = w[3] = 0;
  w[2] = SQ(z->m[0]);
  w[6] = SQ(z->m[1]);
  w[7] = SQ(z->m[2]);
  w[4] = w[5] = SQ(z->mc[0]);
  w[8] = w[9] = SQ(z->mc[1]);
  O[0][0] = O[1][1] = O[3][3] = O[7][7] = 1;
  O[2][2] = z->sba;
  O[6][2] = z->cba;
  O[2][6] = z->cba;
  O[6][6] = -z->sba;
  for (int i = 0; i < 2; i++) {
    O[4 + i][4 + i] = z->UD[0];
    O[8 + i][4 + i] = z->US[0];
    O[4 + i][8 + i] = z->UD[1];
    O[8 + i][8 + i] = z->US[1];
  }
}
/* mass-basis pair p = pr[p]: momentum m_h^2 for pairs with h, else the mean squared mass */
static double momentum(const double w[N], int p) {
  int i = ext[pr[p][0]], j = ext[pr[p][1]];
  return p < 2 ? w[2] : .5 * (w[i] + w[j]);
}
static void to_mass(const double O[N][N], const double *f, double *m,
                    int inv) { /* symmetric 2x2 blocks (2,6), (4,8) between field and mass basis */
  static const int b[2][5] = {{2, 6, 0, 1, 2}, {4, 8, 4, 5, 6}};
  m[3] = f[3];
  for (int k = 0; k < 2; k++) {
    int i = b[k][0], j = b[k][1];
    double a = O[i][i], c = O[j][i], d = O[i][j], e = O[j][j], x = f[b[k][2]], y = f[b[k][3]], z = f[b[k][4]];
    if (inv) {
      double t = c;
      c = d;
      d = t;
    }
    m[b[k][2]] = a * a * x + 2 * a * c * y + c * c * z;
    m[b[k][3]] = a * d * x + (a * e + c * d) * y + c * e * z;
    m[b[k][4]] = d * d * x + 2 * d * e * y + e * e * z;
  }
}
static void self_scalar(const Model *z, const double *q, Self *S) {
  double w[N], O[N][N], f[2][NP] = {{0}}, tm[2][NP];
  static __thread double C[NE][N][N];
  states(z, w, O);
  cubic(q, z->mu, O, C);
  for (int i = 0; i < 4; i += 3)
    for (int a = 0; a < N; a++)
      for (int b = 0; b < N; b++) { /* external legs (2,6) and (4,8) to the mass basis */
        int e = ext[i], g = ext[i + 1];
        double x = C[i][a][b], y = C[i + 1][a][b];
        C[i][a][b] = O[e][e] * x + O[g][e] * y;
        C[i + 1][a][b] = O[e][g] * x + O[g][g] * y;
      }
  for (int k = 0; k < n4; k++) {
    double a = 0, l = 0;
    const Term *t = c4t + k;
    for (int j = 0; j < N; j++) {
      double o = O[t->a][j] * O[t->b][j];
      if (o != 0) {
        a += o * A0(w[j], 0);
        l -= o * w[j];
      }
    }
    f[0][t->e] += .5 * t->c * q[t->n] * a;
    f[1][t->e] += .5 * t->c * q[t->n] * l;
  }
  to_mass(O, f[0], tm[0], 0);
  to_mass(O, f[1], tm[1], 0);
  for (int p = 0; p < NP; p++) {
    double s = momentum(w, p);
    S->c[p] = tm[0][p];
    S->l[p] = tm[1][p];
    for (int a = 0; a < N; a++)
      for (int b = a; b < N; b++) {
        double c = (a == b ? .5 : 1) * C[pr[p][0]][a][b] * C[pr[p][1]][a][b];
        if (fabs(c) > 1e-12) {
          S->c[p] -= c * (w[a] == 0 && w[b] == 0 ? 2 - log(s) : B0(w[a], w[b], s, 0));
          S->l[p] -= c;
        }
      }
  }
}
static void self_energy(const Model *z, const Self *S, double L, const double g[4], double r,
                        double *h) { /* Pi/(16 pi^2) in the field basis */
  double w[N], O[N][N], m[NP], g2 = g[1] * g[1], z2 = g2 + g[0] * g[0], s2 = g[0] * g[0] / z2, e2 = g2 * s2, W = g2 * V * V / 4,
                               Z = z2 * V * V / 4, y2 = g[3] * g[3], t = .5 * y2 * V * V;
  states(z, w, O);
  const double aw = .5 * g2 * AV(W, L), az = z2 * AV(Z, L),
               F[NP] = {aw + az / 4, 0, aw + az / 4, aw + az / 4, aw + az * SQ(.5 - s2), 0, az * s2 * s2};
  to_mass(O, F, m, 0);
  for (int p = 0; p < NP; p++) {
    int i = ext[pr[p][0]], j = ext[pr[p][1]];
    double s = momentum(w, p);
    m[p] += S->c[p] + L * S->l[p];
    if (p < 3) {
      double a = O[2][i] * O[2][j], b = O[6][i] * O[6][j], y = (O[2][i] + r * O[6][i]) * (O[2][j] + r * O[6][j]) * y2;
      m[p] += a * (.25 * z2 * BSV(0, Z, s, L) + .5 * g2 * BSV(0, W, s, L)) + b * .25 * z2 * BSV(w[7], Z, s, L);
      for (int c = 4; c <= 8; c += 4) m[p] += .5 * g2 * b * SQ(O[4][c]) * BSV(w[c], W, s, L);
      m[p] +=
          a * (SQ(g2 * V / 2) * BVV(W, s, L) + .5 * SQ(z2 * V / 2) * BVV(Z, s, L)) + 3 * y * ((4 * t - s) * B0(t, t, s, L) - 2 * A0(t, L));
    } else if (p == 3) {
      for (int k = 2; k <= 6; k += 4) m[p] += .25 * z2 * SQ(O[6][k]) * BSV(w[k], Z, s, L);
      for (int c = 4; c <= 8; c += 4) m[p] += .5 * g2 * SQ(O[4][c]) * BSV(w[c], W, s, L);
      m[p] += 3 * r * r * y2 * (-s * B0(t, t, s, L) - 2 * A0(t, L));
    } else {
      double u = O[4][i] * O[4][j];
      for (int c = 4; c <= 8; c += 4) {
        double x = (.5 - s2) * O[4][i] * O[4][c] - s2 * O[8][i] * O[8][c], y = (.5 - s2) * O[4][j] * O[4][c] - s2 * O[8][j] * O[8][c];
        m[p] += z2 * x * y * BSV(w[c], Z, s, L);
        if (i == j && i == c) m[p] += e2 * BSV(w[c], 0, s, L);
      }
      m[p] += .25 * g2 * u * (SQ(O[6][2]) * BSV(w[2], W, s, L) + SQ(O[6][6]) * BSV(w[6], W, s, L) + BSV(w[7], W, s, L)) +
              3 * r * r * y2 * u * ((t - s) * B0(0, t, s, L) - A0(t, L));
    }
  }
  to_mass(O, m, h, 1);
  for (int p = 0; p < NP; p++) h[p] /= 16 * PI * PI;
}
int match(const Model *z, const Params *p, const double *q0, double Q, const double g[4], int ps, double tol, double *q) {
  double L = 2 * log(Q), v2 = V * V, r = -z->tb, t[2] = {0}, h[NP], e = 1;
  static __thread Self S;
  static __thread Model last;
  static __thread double lastq[NQ];
  if (ps) {
    if (memcmp(&last, z, sizeof last) || memcmp(lastq, q0, sizeof lastq) || S.l[0] == 0) { /* l2, l9 and lh are not in z */
      self_scalar(z, q0, &S);
      last = *z;
      memcpy(lastq, q0, sizeof lastq);
    }
    self_energy(z, &S, L, g, r, h);
  }
  memcpy(q, q0, NQ * sizeof *q);
  Mass P = {-.5 * q0[L1] * v2, SQ(p->MHp) - .5 * v2 * q0[L3], .5 * q0[L6] * v2, SQ(p->M33) - .5 * v2 * q0[L8], z->mu};
  const Mass P0 = P;
  for (int it = 0; it < 100 && e > tol; it++) {
    potential(q, &P, L, g, r, t, ps ? NULL : h);
    double n[4] = {q0[L1] + (t[0] / V - h[0]) / v2, q0[L4] - (h[2] + h[3] - 2 * h[4]) / v2, q0[L5] - (h[2] - h[3]) / v2,
                   q0[L6] + (t[1] / V - h[1]) / v2};
    e = fabs(n[0] - q[L1]) + fabs(n[1] - q[L4]) + fabs(n[2] - q[L5]) + fabs(n[3] - q[L6]);
    q[L1] = n[0];
    q[L4] = n[1];
    q[L5] = n[2];
    q[L6] = n[3];
    Mass R = {-.5 * n[0] * v2 - t[0] / V, P0.m22 - h[4], .5 * n[3] * v2 + t[1] / V, P0.mh2 - h[6], P0.mu + M_SQRT2 * h[5] / V};
    P = R;
    if (!isfinite(e)) return 0;
  }
  return e <= tol;
}
