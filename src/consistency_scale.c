#include "consistency_scale.h"
#include <float.h>
#define K16 (1 / (16 * PI * PI))
/* One-loop beta functions, times 16 pi^2 dt, for general complex couplings. The Yukawa terms in -L are Y_a[i][j]
 * e^c_j (H_a^* L_i), u_a t^c (Q H_a), d_a b^c (H_a^* Q) and f[i][j] eta L_i L_j. */
static void beta_quartic(const double *q, const cplx T[2][2], double Ts, double g1, double g2, double *b) {
  double l1 = q[L1], l2 = q[L2], l3 = q[L3], l4 = q[L4], l8 = q[L8], l9 = q[L9], lh = q[LH], a = g1 * g1, w = g2 * g2;
  cplx l5 = q[L5] + I * q[I5], l6 = q[L6] + I * q[I6], l7 = q[L7] + I * q[I7], lt = q[L10] + I * q[I10], t = T[0][1], tc = T[1][0];
  double T1 = creal(T[0][0]), T2 = creal(T[1][1]), n5 = creal(l5 * conj(l5)), n6 = creal(l6 * conj(l6)), n7 = creal(l7 * conj(l7)),
         nt = creal(lt * conj(lt)), r67 = creal(l6 * conj(l7));
  double x6 = 2 * creal(l6 * tc), x7 = 2 * creal(l7 * tc), xt = 2 * creal(lt * tc), gd = 3 * a + 9 * w, gm = 7.5 * a + 4.5 * w, gs = 12 * a,
         g4 = .75 * a * a + 2.25 * w * w, gx = 1.5 * a * w;
  b[L1] =
      12 * l1 * l1 + 4 * l3 * l3 + 4 * l3 * l4 + 2 * l4 * l4 + 2 * n5 + 24 * n6 + 2 * l8 * l8 + 4 * T1 * l1 + 2 * x6 - gd * l1 + g4 + gx;
  b[L2] =
      12 * l2 * l2 + 4 * l3 * l3 + 4 * l3 * l4 + 2 * l4 * l4 + 2 * n5 + 24 * n7 + 2 * l9 * l9 + 4 * T2 * l2 + 2 * x7 - gd * l2 + g4 + gx;
  b[L3] = (l1 + l2) * (6 * l3 + 2 * l4) + 4 * l3 * l3 + 2 * l4 * l4 + 2 * n5 + 4 * (n6 + n7) + 16 * r67 + 2 * l8 * l9 + 2 * (T1 + T2) * l3 +
          x6 + x7 - gd * l3 + g4 - gx;
  b[L4] = 2 * (l1 + l2) * l4 + 8 * l3 * l4 + 4 * l4 * l4 + 8 * n5 + 10 * (n6 + n7) + 4 * r67 + 2 * nt + 2 * (T1 + T2) * l4 + x6 + x7 -
          gd * l4 + 2 * gx;
  cplx b5 = l5 * (2 * (l1 + l2) + 8 * l3 + 12 * l4 + 2 * (T1 + T2) - gd) + 10 * (l6 * l6 + l7 * l7) + 4 * l6 * l7 + 2 * lt * lt +
            2 * t * (l6 + l7);
  cplx b6 = l6 * (12 * l1 + 6 * l3 + 8 * l4 + 3 * T1 + T2 - gd) + l7 * (6 * l3 + 4 * l4) + l5 * (10 * conj(l6) + 2 * conj(l7) + tc) +
            2 * l8 * lt + t * (l1 + l3 + l4);
  cplx b7 = l7 * (12 * l2 + 6 * l3 + 8 * l4 + T1 + 3 * T2 - gd) + l6 * (6 * l3 + 4 * l4) + l5 * (10 * conj(l7) + 2 * conj(l6) + tc) +
            2 * l9 * lt + t * (l2 + l3 + l4);
  cplx bt =
      lt * (2 * l3 + 4 * l4 + 4 * (l8 + l9) + 8 * lh + T1 + T2 + 2 * Ts - gm) + 6 * (l5 * conj(lt) + l6 * l8 + l7 * l9) + t * (l8 + l9);
  b[L8] = 6 * l1 * l8 + 4 * l3 * l9 + 2 * l4 * l9 + 12 * creal(l6 * conj(lt)) + 4 * l8 * l8 + 8 * l8 * lh + 4 * nt +
          (2 * T1 + 2 * Ts - gm) * l8 + xt + 3 * a * a;
  b[L9] = 6 * l2 * l9 + 4 * l3 * l8 + 2 * l4 * l8 + 12 * creal(l7 * conj(lt)) + 4 * l9 * l9 + 8 * l9 * lh + 4 * nt +
          (2 * T2 + 2 * Ts - gm) * l9 + xt + 3 * a * a;
  b[LH] = 2 * l8 * l8 + 2 * l9 * l9 + 4 * nt + 20 * lh * lh + 4 * Ts * lh - gs * lh + 6 * a * a;
  b[L5] = creal(b5);
  b[I5] = cimag(b5);
  b[L6] = creal(b6);
  b[I6] = cimag(b6);
  b[L7] = creal(b7);
  b[I7] = cimag(b7);
  b[L10] = creal(bt);
  b[I10] = cimag(bt);
}
/* Terms of the form -c (H_a^dagger H_b)(H_c^dagger H_d): coefficients of a^2, b^2, ab, az, bz, |z|^2, z^2, where a =
 * |H1|^2, b = |H2|^2 and z = H1^dagger H2. */
static void add_box(double c, double aa, double bb, double ab, cplx az, cplx bz, double zz, cplx z2, double *b) {
  b[L1] -= 2 * c * aa;
  b[L2] -= 2 * c * bb;
  b[L3] -= c * ab;
  b[L4] -= c * zz;
  b[L5] -= 2 * c * creal(z2);
  b[I5] -= 2 * c * cimag(z2);
  b[L6] -= c * creal(az);
  b[I6] -= c * cimag(az);
  b[L7] -= c * creal(bz);
  b[I7] -= c * cimag(bz);
}
#define N2(z) (creal(z) * creal(z) + cimag(z) * cimag(z))
void rhs_full(const double *z, double *d) {
  const cplx *u = (const cplx *)(z + 3), *Y[2] = {(const cplx *)(z + 11), (const cplx *)(z + 29)}, *f = (const cplx *)(z + 47);
  const double *q = z + ZQ;
  double g1 = z[0], g2 = z[1], g3 = z[2], a = g1 * g1, w = g2 * g2, s = g3 * g3;
  cplx *du = (cplx *)(d + 3), *dY[2] = {(cplx *)(d + 11), (cplx *)(d + 29)}, *df = (cplx *)(d + 47);
  const cplx *D = u + 2;
  cplx Kab[2][2][3][3], G[2][2][3][3], W[2][2]; /* K_ab = Y_a Y_b^dagger, G_ab = Y_a^dagger Y_b */
  for (int m = 0; m < 2; m++)
    for (int n = 0; n < 2; n++) {
      cplx t = 0;
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
          cplx k = 0, g = 0;
          for (int l = 0; l < 3; l++) {
            k += Y[m][3 * i + l] * conj(Y[n][3 * j + l]);
            g += conj(Y[m][3 * l + i]) * Y[n][3 * l + j];
          }
          Kab[m][n][i][j] = k;
          G[m][n][i][j] = g;
          if (i == j) t += k;
        }
      W[m][n] = 3 * (D[m] * conj(D[n]) + conj(u[m]) * u[n]) + t;
    }
  /* f f^dagger for f = antisymmetric (f01, f02, f12) */
  const cplx F[3][3] = {{0, f[0], f[1]}, {-f[0], 0, f[2]}, {-f[1], -f[2], 0}};
  cplx FF[3][3];
  double tf = 0;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      FF[i][j] = 0;
      for (int l = 0; l < 3; l++) FF[i][j] += F[i][l] * conj(F[j][l]);
      if (i == j) tf += creal(FF[i][i]);
    }
  double Ts = 4 * tf, nu = N2(u[0]) + N2(u[1]), nd = N2(D[0]) + N2(D[1]);
  for (int m = 0; m < 2; m++) {
    cplx vu = 0, vd = 0;
    for (int n = 0; n < 2; n++) {
      vu += conj(W[m][n]) * u[n] - 2 * D[n] * conj(D[m]) * u[n];
      vd += W[m][n] * D[n] - 2 * u[n] * conj(u[m]) * D[n];
    }
    du[m] = K16 * (vu + u[m] * (1.5 * nu + .5 * nd - 17. / 12 * a - 2.25 * w - 8 * s));
    du[2 + m] = K16 * (vd + D[m] * (1.5 * nd + .5 * nu - 5. / 12 * a - 2.25 * w - 8 * s));
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        cplx t = W[m][0] * Y[0][3 * i + j] + W[m][1] * Y[1][3 * i + j] - (3.75 * a + 2.25 * w) * Y[m][3 * i + j];
        for (int l = 0; l < 3; l++)
          t += Y[m][3 * i + l] * (G[0][0][l][j] + G[1][1][l][j]) +
               (.5 * (Kab[0][0][i][l] + Kab[1][1][i][l]) + 2 * FF[i][l]) * Y[m][3 * l + j];
        dY[m][3 * i + j] = K16 * t;
      }
  }
  for (int k = 0; k < 3; k++) {
    int i = k == 2, j = k ? 2 : 1;
    cplx t = (Ts - 1.5 * a - 4.5 * w) * F[i][j];
    for (int l = 0; l < 3; l++)
      t += 4 * FF[i][l] * F[l][j] + .5 * ((Kab[0][0][i][l] + Kab[1][1][i][l]) * F[l][j] + F[i][l] * (Kab[0][0][j][l] + Kab[1][1][j][l]));
    df[k] = K16 * t;
  }
  double *b = d + ZQ;
  beta_quartic(q, W, Ts, g1, g2, b);
  /* quark box: -6 [ |A|^4 + |B|^4 + 2 |A|^2 |B|^2 - 2 |A^dagger B|^2 ], A = sum u_a H_a, B = sum d_a^* H_a */
  {
    cplx A[2] = {u[0], u[1]}, B[2] = {conj(D[0]), conj(D[1])}, p = conj(A[0]) * A[1], r = conj(B[0]) * B[1], c12 = conj(A[0]) * B[1],
         c21 = conj(A[1]) * B[0], S = p + r;
    double a1 = N2(A[0]), a2 = N2(A[1]), b1 = N2(B[0]), b2 = N2(B[1]);
    cplx c11 = conj(A[0]) * B[0], c22 = conj(A[1]) * B[1];
    double s1 = a1 + b1, s2 = a2 + b2; /* (|A|^2 + |B|^2)^2 - 2 |A^dagger B|^2 */
    add_box(6, s1 * s1 - 2 * N2(c11), s2 * s2 - 2 * N2(c22), 2 * s1 * s2 - 4 * creal(c11 * conj(c22)),
            2 * s1 * S - 2 * (c12 * conj(c11) + c11 * conj(c21)), 2 * s2 * S - 2 * (c12 * conj(c22) + c22 * conj(c21)),
            2 * N2(S) - 2 * (N2(c12) + N2(c21)), S * S - 2 * c12 * conj(c21), b);
  }
#define TR(A, B)                                               \
  ({                                                           \
    cplx t_ = 0;                                               \
    for (int i = 0; i < 3; i++)                                \
      for (int j = 0; j < 3; j++) t_ += (A)[i][j] * (B)[j][i]; \
    t_;                                                        \
  })
  add_box(2, creal(TR(G[0][0], G[0][0])), creal(TR(G[1][1], G[1][1])), 2 * creal(TR(G[0][0], G[1][1])), 2 * conj(TR(G[0][0], G[0][1])),
          2 * conj(TR(G[1][1], G[0][1])), 2 * creal(TR(G[0][1], G[1][0])), conj(TR(G[0][1], G[0][1])), b);
  if (tf > 0) {
    cplx t = 16 * TR(FF, Kab[0][1]);
    b[L8] -= 16 * creal(TR(FF, Kab[0][0]));
    b[L9] -= 16 * creal(TR(FF, Kab[1][1]));
    b[L10] -= creal(t);
    b[I10] -= cimag(t);
    b[LH] -= 32 * creal(TR(FF, FF));
  }
  for (int i = 0; i < NQ; i++) b[i] *= K16;
  d[0] = K16 * 22. / 3 * a * g1;
  d[1] = -3 * K16 * w * g2;
  d[2] = -7 * K16 * s * g3;
}
void rhs_top(const double *z, double *d) {
  double g1 = z[0], g2 = z[1], g3 = z[2], y = z[3], r = z[4], k = 4.5 * (y * y + r * r) - 8 * g3 * g3 - 2.25 * g2 * g2 - 17. / 12 * g1 * g1;
  const cplx T[2][2] = {{3 * y * y, 3 * y * r}, {3 * y * r, 3 * r * r}};
  double y2 = y * y, r2 = r * r, yr = y * r, *b = d + ZT;
  beta_quartic(z + ZT, T, 0, g1, g2, b);
  add_box(6, y2 * y2, r2 * r2, 2 * y2 * r2, 2 * y2 * yr, 2 * r2 * yr, 2 * y2 * r2, y2 * r2, b);
  for (int i = 0; i < NQ; i++) b[i] *= K16;
  d[0] = K16 * 22. / 3 * g1 * g1 * g1;
  d[1] = -3 * K16 * g2 * g2 * g2;
  d[2] = -7 * K16 * g3 * g3 * g3;
  d[3] = K16 * k * y;
  d[4] = K16 * k * r;
}

/* Boundedness from below: V_red of Sec. 4.2 with |H1|^2 = a, |H2|^2 = 1 - a and H1^dagger H2 = u + i w. For real
 * couplings the minimum over u and w is known exactly, so only a = sin^2(theta) is scanned. The imaginary parts come
 * from the lepton phases and stay tiny. We do not minimise over them but subtract their largest possible effect. */
#define NTH 65
static double sn[NTH], cs[NTH];
__attribute__((constructor)) static void th_init(void) {
  for (int i = 0; i < NTH; i++) {
    sn[i] = sin(PI / 2 * i / (NTH - 1));
    cs[i] = cos(PI / 2 * i / (NTH - 1));
  }
}
/* same arithmetic with or without AVX2, only faster */
#if defined(__x86_64__) && defined(__gnu_linux__)
#define SIMD __attribute__((target_clones("avx2", "default")))
#else
#define SIMD
#endif
static inline __attribute__((always_inline)) double v_u(double c0, double k2, double g, double b0, double l10, double ih, double u) {
  double B = b0 + 2 * l10 * u, m = B < 0 ? B : 0;
  return c0 + u * (k2 * u + 2 * g) - ih * m * m;
}
static inline __attribute__((always_inline)) double clip(double u, double R) { return u > R ? R : u < -R ? -R : u; }
static inline __attribute__((always_inline)) double v_th(const double *q, double s, double c) {
  double a = s * s, b = c * c, R2 = a * b, R = s * c, dl = q[L4] - q[L5], k2 = dl >= 0 ? q[L4] + q[L5] : 2 * q[L5], ih = .25 / q[LH];
  double c0 = .5 * q[L1] * a * a + .5 * q[L2] * b * b + q[L3] * R2 + (dl < 0 ? dl * R2 : 0), g = q[L6] * a + q[L7] * b,
         b0 = q[L8] * a + q[L9] * b - fabs(q[I10]), l = q[L10];
  double k3 = k2 - 4 * ih * l * l, g3 = g - 2 * ih * l * b0, v = v_u(c0, k2, g, b0, l, ih, R), t;
#define TRY(x)                      \
  t = v_u(c0, k2, g, b0, l, ih, x); \
  v = t < v ? t : v
  TRY(-R);
  TRY(clip(k2 > 1e-14 ? -g / k2 : 0, R));
  TRY(clip(k3 > 1e-14 ? -g3 / k3 : 0, R));
  TRY(clip(fabs(l) > 1e-14 ? -b0 / (2 * l) : 0, R));
#undef TRY
  return v;
}
/* Minimum of V_red, as a lower bound. At its minimum V_red touches a trigonometric polynomial of degree 4 in theta
 * from below, and the second derivative of that polynomial is at most 16 a + 2 b^2/lh. So in a cell of w grid steps
 * V_red cannot be smaller than the smaller of its two end values minus e w^2. We halve the cells until this bound is
 * within 1e-9 of the smallest value found, or until it is above 1e-3, where only the sign matters. */
SIMD double min_vred(const double *q) {
  if (!(q[LH] > 0)) return -INFINITY;
  double v[NTH], m = INFINITY, a = 0, b = fabs(q[L8]) + fabs(q[L9]) + fabs(q[L10]) + fabs(q[I10]), big = 1e-3;
  for (int i = L1; i <= L7; i++) a += fabs(q[i]);
  double e = SQ(PI / 2 / (NTH - 1)) / 8 * (16 * a + 2 * b * b / q[LH]), im = .5 * fabs(q[I5]) + fabs(q[I6]) + fabs(q[I7]);
  big += im;
  for (int i = 0; i < NTH; i += 4) { /* 17 nodes settle clearly positive cases */
    m = fmin(m, v_th(q, sn[i], cs[i]));
    if (m - 16 * e <= big) break;
  }
  if (m - 16 * e > big) return m - 16 * e - im;
  m = INFINITY;
  for (int i = 0; i < NTH; i++) v[i] = v_th(q, sn[i], cs[i]);
  for (int i = 0; i < NTH; i++) m = v[i] < m ? v[i] : m;
  double low = INFINITY;
  struct {
    double x, w, l, r;
  } c[64];
  for (int i = 0; i < NTH - 1 && m >= -1e-3; i++) {
    int n = 1;
    c[0].x = i, c[0].w = 1, c[0].l = v[i], c[0].r = v[i + 1];
    while (n) {
      double x = c[--n].x, w = c[n].w, l = c[n].l, r = c[n].r, lb = fmin(l, r) - e * w * w;
      if (lb >= fmin(m - 1e-9, big) || w < 1e-12) {
        low = fmin(low, lb);
        continue;
      }
      double t = (x + w / 2) * PI / 2 / (NTH - 1), f = v_th(q, sin(t), cos(t));
      m = fmin(m, f);
      c[n].w = c[n + 1].w = w / 2;
      c[n].x = x, c[n].l = l, c[n].r = f;
      n++;
      c[n].x = x + w / 2, c[n].l = f, c[n].r = r;
      n++;
    }
  }
  return (m < -1e-3 ? m : low) - im;
}
/* Tree-level unitarity: all eigenvalues of the two-particle matrix must be below 8 pi in magnitude. For real quartics
 * the matrix splits into blocks of fixed hypercharge, isospin and CP, and we test 8 pi -+ M with a Cholesky
 * factorisation. Imaginary parts only connect different blocks. Their norm is at most 5 (|Im l5| + |Im l6| + |Im l7|
 * + |Im l10|), which we subtract from the limit. */
static int below(const double *m, int n, double x) { /* all |eigenvalues| of the symmetric n x n matrix < x */
  double g = 0;
  for (int i = 0; i < n; i++) {
    double r = 0;
    for (int j = 0; j < n; j++) r += fabs(m[n * i + j]);
    g = fmax(g, r);
  }
  if (g < x) return 1; /* Gershgorin */
  for (int s = -1; s <= 1; s += 2) {
    double l[16];
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= i; j++) {
        double t = s * m[n * i + j] + (i == j ? x : 0);
        for (int k = 0; k < j; k++) t -= l[n * i + k] * l[n * j + k];
        if (i == j) {
          if (!(t > 0)) return 0;
          l[n * i + i] = sqrt(t);
        } else
          l[n * i + j] = t / l[n * j + j];
      }
  }
  return 1;
}
int unitary(const double *q, double x) {
  x -= 5 * (fabs(q[I5]) + fabs(q[I6]) + fabs(q[I7]) + fabs(q[I10]));
  double r = M_SQRT2, l1 = q[L1], l2 = q[L2], l3 = q[L3], l4 = q[L4], l5 = q[L5], l6 = r * q[L6], l7 = r * q[L7], l8 = q[L8], l9 = q[L9],
         lt = q[L10], lh = q[LH];
  const double A[16] = {3 * l1, 2 * l3 + l4,          3 * l6, r * l8, 2 * l3 + l4, 3 * l2, 3 * l7, r * l9, 3 * l6,
                        3 * l7, l3 + 2 * l4 + 3 * l5, 2 * lt, r * l8, r * l9,      2 * lt, 4 * lh};
  const double B[9] = {l1, l4, l6, l4, l2, l7, l6, l7, l3 + l5}, C[9] = {l1, l5, l6, l5, l2, l7, l6, l7, l3 + l4}, D[4] = {l8, lt, lt, l9};
  return fabs(l3 + 2 * l4 - 3 * l5) < x && fabs(l3 - l5) < x && fabs(l3 - l4) < x && below(A, 4, x) && below(B, 3, x) && below(C, 3, x) &&
         below(D, 2, x);
}
int violation(const double *q) {
  double m = 0;
  for (int i = 0; i < NQ; i++) {
    if (!isfinite(q[i])) return PERTURBATIVITY;
    m = fmax(m, fabs(q[i]));
  }
  if (!(q[LH] > 0)) return BFB;
  if (m > 4 * PI) return PERTURBATIVITY;
  if (!unitary(q, 8 * PI)) return UNITARITY;
  double v = min_vred(q);
  return v < -1e-6 ? BFB : v <= 1e-6 ? MARGINAL : OK_;
}
static int bad(const double *z, int n) {
  const double lim = 4 * PI;
  double y = 0;
  if (n == NZ) {
    for (int k = 0; k < 4; k++) y = fmax(y, SQ(z[3 + 2 * k]) + SQ(z[4 + 2 * k]));
    double s[3] = {0, 0, 0};
    for (int i = 11; i < 29; i++) s[0] += SQ(z[i]);
    for (int i = 29; i < 47; i++) s[1] += SQ(z[i]);
    for (int i = 47; i < 53; i++) s[2] += 4 * SQ(z[i]); /* 2|f| as spectral norm; Frobenius norms bound those of Y1, Y2 */
    for (int k = 0; k < 3; k++) y = fmax(y, s[k]);
  } else
    y = fmax(SQ(z[3]), SQ(z[4]));
  return y < lim ? violation(z + n - NQ) : YUKAWA;
}

/* Dormand-Prince 5(4) integrator with its 4th-order interpolant. The conditions are tested at four scales per step,
 * and the first violation is found by bisection. */
double evolve(Rhs *rhs, int n, const double *z0, double t0, double t1, double rtol, int *why) {
  static const double A[7][6] = {{0},
                                 {1. / 5},
                                 {3. / 40, 9. / 40},
                                 {44. / 45, -56. / 15, 32. / 9},
                                 {19372. / 6561, -25360. / 2187, 64448. / 6561, -212. / 729},
                                 {9017. / 3168, -355. / 33, 46732. / 5247, 49. / 176, -5103. / 18656},
                                 {35. / 384, 0, 500. / 1113, 125. / 192, -2187. / 6784, 11. / 84}};
  static const double E[7] = {71. / 57600, 0, -71. / 16695, 71. / 1920, -17253. / 339200, 22. / 525, -1. / 40},
                      P[7] = {-12715105075. / 11282082432.,  0,
                              87487479700. / 32700410799.,   -10690763975. / 1880347072.,
                              701980252875. / 199316789632., -1453857185. / 822651844.,
                              69997945. / 29380423.};
  double z[NZ], k[7][NZ], y[NZ], c[5][NZ], t = t0, h = .5, atol = rtol * 1e-2;
  memcpy(z, z0, n * sizeof *z);
  if ((*why = bad(z, n))) return 0;
  rhs(z, k[0]);
  for (int step = 0; step < 100000 && t < t1; step++) {
    h = fmin(h, t1 - t);
    for (int s = 1; s < 7; s++) {
      for (int i = 0; i < n; i++) {
        double a = 0;
        for (int j = 0; j < s; j++) a += A[s][j] * k[j][i];
        y[i] = z[i] + h * a;
      }
      rhs(y, k[s]);
    }
    double e = 0;
    for (int i = 0; i < n; i++) {
      double a = 0;
      for (int s = 0; s < 7; s++) a += E[s] * k[s][i];
      e += SQ(h * a / (atol + rtol * fmax(fabs(z[i]), fabs(y[i]))));
    }
    e = sqrt(e / n);
    if (!(e <= 1)) {
      h *= isfinite(e) ? fmax(.2, .9 * pow(e, -.2)) : .1;
      if (h < 1e-10) {
        *why = NOSCALE;
        return t / M_LN10;
      }
      continue;
    }
    for (int i = 0; i < n; i++) {
      double dy = y[i] - z[i], b = h * k[0][i] - dy, a = 0;
      for (int s = 0; s < 7; s++) a += P[s] * k[s][i];
      c[0][i] = z[i];
      c[1][i] = dy;
      c[2][i] = b;
      c[3][i] = dy - h * k[6][i] - b;
      c[4][i] = h * a;
    }
#define AT(th)                                                                            \
  for (int i = 0; i < n; i++) {                                                           \
    double u_ = 1 - (th);                                                                 \
    y[i] = c[0][i] + (th) * (c[1][i] + u_ * (c[2][i] + (th) * (c[3][i] + u_ * c[4][i]))); \
  }
    double lo = 0;
    for (int j = 1; j <= 4; j++) {
      double hi = .25 * j;
      AT(hi)
      int w = bad(y, n);
      if (w) {
        while ((hi - lo) * h > .1 * rtol) {
          double m = .5 * (lo + hi);
          AT(m) if (bad(y, n)) hi = m;
          else lo = m;
        }
        AT(hi) int w1 = bad(y, n);
        *why = w1 == MARGINAL ? w : w1;
        return (t + lo * h) / M_LN10; /* the sampled scale beyond a marginal crossing decides */
      }
      lo = hi;
    }
#undef AT
    t += h;
    memcpy(z, y, n * sizeof *z);
    memcpy(k[0], k[6], n * sizeof *z);
    h *= fmin(5, .9 * pow(fmax(e, 1e-10), -.2));
  }
  *why = t < t1 ? NOSCALE : OK_;
  return t1 / M_LN10;
}

/* The 18 boundary choices of Sec. 4.5: tree level, EP and PS, each with the default input, 2 Q0, y_t +-2% and g_s
 * +-3%. */
void quartics(const Params *p, const Model *z, double *q) {
  double r[NQ] = {z->lam1, p->lam2, p->lam3, p->lam4, p->lam5, p->lam6, p->lam7, p->lam8, p->lam9, p->lam10, p->lamh};
  memcpy(q, r, sizeof r);
}
static void sm_run(double Q, double g[4]) { /* one-loop SM running from Q_sm */
  double t = log(Q / cfg.Q_sm), a[3], y = g[3], s = 0;
  static const double b[3] = {41. / 6, -19. / 6, -7}, c[3] = {-17. / 12, -2.25, -8};
  for (int i = 0; i < 3; i++) {
    double x = 1 / (1 - 2 * K16 * b[i] * g[i] * g[i] * t);
    a[i] = g[i] * g[i];
    g[i] *= sqrt(x);
  }
  double E = 1; /* y^2 = y0^2 E^2 / (1 - 9 K16 y0^2 int E^2), E = exp(gauge part); Simpson rule for the integral */
  for (int k = 0; k <= 8; k++) {
    double u = t * k / 8;
    E = 1;
    for (int i = 0; i < 3; i++) E *= pow(1 - 2 * K16 * b[i] * a[i] * u, -c[i] / b[i]);
    s += (k == 0 || k == 8 ? 1 : k & 1 ? 4 : 2) * E;
  }
  g[3] = y * sqrt(E / (1 - 9 * K16 * y * y * s * t / 24));
}
static const int matched[NMATCH] = {L1, L4, L5, L6};
double heaviest(const Model *z) { return fmax(cfg.Q_sm, fmax(z->mc[1], fmax(z->m[1], z->m[2]))); }
int in_hierarchy(const Model *z) {
  double hi = fmax(z->mc[1], fmax(z->m[1], z->m[2])), lo = fmin(z->mc[0], fmin(z->m[1], z->m[2])), M = SQ(z->mu / z->mc[0]);
  return hi / lo <= cfg.max_ratio && M / (16 * PI * PI) <= cfg.max_eps_loop;
}
/* Starting values g', g, g_s, y_t, rho_t and quartics for choice k = 6*scheme + input, and ln Q. */
static int boundary(const Params *p, const Model *z, const double *q0, double Q0, int k, double tol, double *b, double *t) {
  int sch = k / 6, v = k % 6;
  double g[4] = {cfg.gp_sm, cfg.g_sm, cfg.gs_sm, cfg.yt_sm}, Q = Q0 * (v == 1 ? 2 : 1);
  if (v > 1) g[v < 4 ? 3 : 2] *= v < 4 ? (v == 2 ? 1.02 : .98) : (v == 4 ? 1.03 : .97);
  sm_run(Q, g);
  memcpy(b, g, sizeof g);
  b[4] = -z->tb * g[3];
  *t = log(Q);
  memcpy(b + ZT, q0, NQ * sizeof *q0);
  return !sch || match(z, p, q0, Q, g, sch - 1, tol, b + ZT);
}
double scale_top(const Params *p, const Model *z, int k, const double shift[NMATCH], double rtol) {
  double q0[NQ], b[ZT + NQ], t;
  int why;
  quartics(p, z, q0);
  if (!boundary(p, z, q0, heaviest(z), k, rtol, b, &t)) return 0;
  for (int j = 0; j < NMATCH; j++) b[ZT + matched[j]] += shift[j];
  double L = evolve(rhs_top, ZT + NQ, b, t, cfg.log10_ceiling * M_LN10, rtol, &why);
  return why >= MARGINAL ? 0 : L;
}
void shift_size(const Params *p, const Model *z, double rtol, double d[NMATCH]) {
  double q0[NQ], b[ZT + NQ], t;
  quartics(p, z, q0);
  memset(d, 0, NMATCH * sizeof *d);
  if (boundary(p, z, q0, heaviest(z), 7, rtol, b, &t))
    for (int j = 0; j < NMATCH; j++) d[j] = fabs(b[ZT + matched[j]] - q0[matched[j]]);
}
/* Extends a top-only starting vector to the complete system: adds y_b, rho_b and the lepton couplings. */
static void full_state(const Model *z, const double *b, double *full) {
  memset(full, 0, NZ * sizeof *full);
  cplx *u = (cplx *)(full + 3), *Y1 = (cplx *)(full + 11), *Y2 = (cplx *)(full + 29), *f = (cplx *)(full + 47);
  memcpy(full, b, 3 * sizeof *b);
  u[0] = b[3];
  u[1] = b[4];
  u[2] = M_SQRT2 * cfg.mb_run / V;
  u[3] = -z->tb * u[2];
  f[1] = z->F[0][2] / 2;
  f[2] = z->F[1][2] / 2;
  for (int i = 0; i < 3; i++) {
    Y1[4 * i] = M_SQRT2 * ML[i] / V;
    for (int j = 0; j < 3; j++) Y2[3 * i + j] = conj(z->D[i][j]);
  }
  memcpy(full + ZQ, b + ZT, NQ * sizeof *b);
}
void consistency(const Params *p, const Model *z, Scale *s) {
  double q0[NQ], full[NZ], ceil_ = cfg.log10_ceiling * M_LN10;
  memset(s, 0, sizeof *s);
  quartics(p, z, q0);
  s->Q0 = heaviest(z);
  s->in_domain = in_hierarchy(z);
  s->lim = -1;
  if (!s->in_domain) {
    s->status = 2;
    s->Lc = NAN;
    return;
  }
  for (int k = 0; k < VARIANTS; k++) {
    double *g = s->start[k], *q = g + ZT;
    if (!boundary(p, z, q0, s->Q0, k, 1e-10, g, &s->t0[k])) {
      s->why[k] = NOSCALE;
      s->L[k] = NAN;
      continue;
    }
    for (int j = 0; j < NMATCH; j++) s->ds[k][j] = fabs(q[matched[j]] - q0[matched[j]]);
    full_state(z, g, full);
    s->L[k] = evolve(rhs_full, NZ, full, s->t0[k], ceil_, RTOL, &s->why[k]);
  }
  s->Lc = INFINITY;
  for (int k = 0; k < VARIANTS; k++) {
    if (s->why[k] >= MARGINAL)
      s->status = 2;
    else if (s->L[k] == 0 && s->status == 0)
      s->status = 1;
    if (s->L[k] < s->Lc) {
      s->Lc = s->L[k];
      s->lim = k;
    }
  }
  if (s->status == 2) s->Lc = NAN;
}
static void tree_shift(Scale *s) { /* the tree scheme has no matching shift of its own: largest EP shift */
  for (int i = 0; i < NMATCH; i++) {
    double m = 0;
    for (int k = 6; k < 12; k++) m = fmax(m, s->ds[k][i]);
    for (int k = 0; k < 6; k++) s->ds[k][i] = m;
  }
}
/* Scale of a shifted or two-loop run. A failed integration counts as 0, like an inconsistent starting point. A
 * marginal run ends at the lower scale. */
static double supplementary(Rhs *rhs, const double *y, double t0, double t1) {
  int why;
  double L = evolve(rhs, ZT + NQ, y, t0, t1, RTOL, &why);
  return why == NOSCALE ? 0 : L;
}
void checks(Scale *s) {
  double ceil_ = cfg.log10_ceiling * M_LN10;
  tree_shift(s);
  s->Lc1 = s->Lc2 = INFINITY;
  for (int i = 0; i < SHIFTS; i++) s->Lshift[i] = INFINITY;
  static const double step[4] = {-2, -1, 1, 2};
  for (int k = 0; k < VARIANTS; k++) {
    s->Lc1 = fmin(s->Lc1, supplementary(rhs_top, s->start[k], s->t0[k], ceil_));
    s->Lc2 = fmin(s->Lc2, supplementary(rhs_top2, s->start[k], s->t0[k], ceil_));
    for (int i = 0; i < SHIFTS; i++) {
      double y[ZT + NQ];
      memcpy(y, s->start[k], sizeof y);
      for (int j = 0; j < NMATCH; j++)
        if (i / 4 == j || i / 4 == NMATCH) y[ZT + matched[j]] += step[i % 4] * s->ds[k][j];
      s->Lshift[i] = fmin(s->Lshift[i], supplementary(rhs_top, y, s->t0[k], ceil_));
    }
  }
}
void scales(const Params *p, const Model *z, Out *o) {
  Scale s;
  consistency(p, z, &s);
  if (!s.in_domain) return; /* the columns stay NaN */
  o->Q0 = s.Q0;
  o->vacuum = vacuum(p, z);
  o->rg_status = s.status;
  o->lgLc_from = s.lim;
  o->lgLc = s.Lc;
  memcpy(&o->lgL_tree, s.L, sizeof s.L);
  if (s.status) return;
  memcpy(&o->dl1, s.ds[12], sizeof s.ds[12]);
  if (s.Lc < cfg.lgL_checks) return;
  checks(&s);
  o->lgLc_top = s.Lc1;
  o->lgLc_2loop = s.Lc2;
  memcpy(&o->lgLc_l1_m2, s.Lshift, sizeof s.Lshift);
}
/* Prints the running for the 18 choices, also with l1 shifted by -1 and -2 matching corrections, in 200 steps.
 * Columns: choice, shift, log10 Q, quartics, largest |eigenvalue|/(8 pi) and the minimum of V_red. */
void flow(const char *name, const Params *p, const Model *z) {
  Scale s;
  consistency(p, z, &s);
  if (s.status) {
    fprintf(stderr, "%s has no scale\n", name);
    return;
  }
  tree_shift(&s);
  for (int c = 0; c < VARIANTS; c++)
    for (int n = 0; n < 3; n++) {
      double y[NZ], t = s.t0[c], e, h;
      int why;
      full_state(z, s.start[c], y);
      y[ZQ + L1] -= n * s.ds[c][0];
      e = evolve(rhs_full, NZ, y, t, cfg.log10_ceiling * M_LN10, RTOL, &why);
      if (e <= 0 || why == NOSCALE) continue; /* fails at the boundary itself, or no integration */
      h = (e * M_LN10 - t) / 2000;
      for (int i = 0; i <= 2000; i++, t += h) {
        if (i % 10 == 0) {
          const double *q = y + ZQ;
          double a = 0, b = 100;
          while (b - a > 1e-4) {
            double m = .5 * (a + b);
            if (unitary(q, m))
              b = m;
            else
              a = m;
          }
          printf("%s,%d,%d,%.5f", name, c, n, t / M_LN10);
          for (int j = 0; j <= LH; j++) printf(",%.6g", q[j]);
          printf(",%.5g,%.5g\n", b / (8 * PI), min_vred(q));
        }
        double k[4][NZ], w[NZ];
        rhs_full(y, k[0]);
        for (int r = 1; r < 4; r++) {
          for (int j = 0; j < NZ; j++) w[j] = y[j] + (r < 3 ? .5 : 1) * h * k[r - 1][j];
          rhs_full(w, k[r]);
        }
        for (int j = 0; j < NZ; j++) y[j] += h / 6 * (k[0][j] + 2 * k[1][j] + 2 * k[2][j] + k[3][j]);
      }
    }
}
