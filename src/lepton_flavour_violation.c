#include <gsl/gsl_integration.h>

#include "zee.h"
/* Lepton flavour violation (Sec. 3.2 of the paper). The dipole amplitude is T = e eps* ubar_J m_I i sigma q (A_L P_L
 * + A_R P_R) u_I, and index 0 stands for L, 1 for R. Goldstone and gauge-boson loops and boxes with quarks are not
 * included. */
#define K16 (1 / (16 * PI * PI))
#define E2 (4 * PI * cfg.alpha)
typedef cplx Mat[3][3];
static void dag(const Mat a, Mat r) {
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) r[i][j] = conj(a[j][i]);
}
static cplx dd(const Mat a, int j, int i) {
  cplx r = 0;
  for (int k = 0; k < 3; k++) r += conj(a[k][j]) * a[k][i];
  return r;
} /* (a^dagger a)_ji */

/* One-loop dipoles for an on-shell photon, with the full dependence on the lepton masses. */
static const double gl4x[4] = {.06943184420297371, .33000947820757187, .6699905217924281, .9305681557970262},
                    gl4w[4] = {.17392742256872693, .32607257743127307, .32607257743127307, .17392742256872693};
static void neutral_dipole(const Mat L, double M, int J, int I_, cplx A[2]) { /* photon on the lepton k */
  double mi = ML[I_], mj = ML[J], M2 = M * M;
  for (int k = 0; k < 3; k++) {
    double mk = ML[k], flip = 0, ei = 0, ej = 0;
    cplx a = L[J][k] * L[k][I_], b = conj(L[k][J] * L[I_][k]), c = L[J][k] * conj(L[I_][k]), d = conj(L[k][J]) * L[k][I_];
    if (a == 0 && b == 0 && c == 0 && d == 0) continue;
    for (int n = 0; n < NX; n++)
      for (int g = 0; g < 4; g++) { /* y on the scalar line, x = (1-y) t */
        double y = qx[n], r = qy[n], x = r * gl4x[g],
               w = qw[n] * r * gl4w[g] / (r * mk * mk + y * M2 - (r - x) * y * mi * mi - x * y * mj * mj);
        flip += w * r;
        ei += w * y * (r - x);
        ej += w * y * x;
      }
    flip *= mk / mi;
    ej *= mj / mi;
    A[0] += K16 * (flip * b + ei * d + ej * c);
    A[1] += K16 * (flip * a + ei * c + ej * d);
  }
}
static void charged_dipole(const Model *z, int J, int I_, cplx A[2]) { /* photon on the scalar, massless neutrino */
  double mi = ML[I_], mj = ML[J];
  cplx DD = dd(z->D, J, I_), FF = dd(z->F, J, I_);
  for (int k = 0; k < 2; k++) {
    double M2 = SQ(z->mc[k]), i = 0, j = 0;
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++) { /* x + y = s; smooth */
        double s = gl4x[a], x = s * gl4x[b], y = s - x,
               w = gl4w[a] * gl4w[b] * s * (1 - s) / (s * M2 - (1 - s) * (x * mi * mi + y * mj * mj));
        i += w * x;
        j += w * y;
      }
    j *= mj / mi;
    double u = SQ(z->UD[k]), v = SQ(z->US[k]);
    A[0] -= K16 * (i * u * DD + j * v * FF);
    A[1] -= K16 * (i * v * FF + j * u * DD);
  }
}

/* Two-loop Barr-Zee diagrams: arXiv:1511.08880, Eqs. (20)-(26), and arXiv:1502.04199. */
static double FH(double z) {
  double r = 0;
  for (int i = 0; i < NX; i++) {
    double y = qx[i] * qy[i];
    r += qw[i] * (1 - 2 * y) * lr(y, z);
  }
  return z / 2 * r;
}
static double FA(double z) {
  double r = 0;
  for (int i = 0; i < NX; i++) r += qw[i] * lr(qx[i] * qy[i], z);
  return z / 2 * r;
}
static double F2(double z) {
  double r = 0;
  for (int i = 0; i < NX; i++) {
    double y = qx[i] * qy[i];
    r += qw[i] * y * lr(y, z);
  }
  return -r / 2;
}
static double Gf(double z) {
  double r = 0;
  for (int i = 0; i < NX; i++) {
    double y = qx[i] * qy[i] / z, u = y - 1;
    r += qw[i] * (fabs(u) < 1e-3 ? .5 - u / 3 + u * u / 4 - u * u * u / 5 : (1 - lr(y, 1)) / u);
  }
  return -r / 2;
}
/* A_R[J][I] = L[J][I] K/m_I and A_L[J][I] = conj(L[I][J] K)/m_I for each neutral scalar */
static void bz_kernels(const Model *z, const Mat L[3], cplx K[3]) {
  double sw2 = cfg.sw2, cw2 = 1 - sw2, t2 = sw2 / cw2, Z2 = SQ(cfg.MZ), kf[3] = {z->sba - z->tb * z->cba, z->cba + z->tb * z->sba, z->tb};
  struct {
    double m, nc, q, t3;
  } f[3] = {{cfg.m_t, 3, 2. / 3, .5}, {cfg.m_b, 3, -1. / 3, -.5}, {ML[TAU], 1, -1, -.5}};
  for (int p = 0; p < 3; p++) {
    double mp2 = SQ(z->m[p]);
    K[p] = 0;
    for (int a = 0; a < 3; a++) {
      double m = f[a].m, S, P, x = m * m / mp2, y = m * m / Z2, zc = (1 - 4 * sw2) * (2 * f[a].t3 - 4 * f[a].q * sw2) / (16 * sw2 * cw2);
      if (a == 2) {
        S = creal(L[p][2][2]);
        P = cimag(L[p][2][2]);
      } else {
        S = p < 2 ? m / V * kf[p] : 0;
        P = p < 2 ? 0 : (a ? -1 : 1) * m / V * kf[2];
      }
      double Hx = FH(x), Hy = FH(y), Ax = FA(x), Ay = FA(y);
      K[p] -= cfg.alpha * f[a].nc * f[a].q / (8 * PI * PI * PI * m) *
              (f[a].q * (S * Hx + I * P * Ax) + zc * (S * (x * Hy - y * Hx) + I * P * (x * Ay - y * Ax)) / (x - y));
    }
    if (p == 2) continue;
    double x = SQ(cfg.MW) / mp2, y = SQ(cfg.MW) / Z2, h = FH(x), a = FA(x), g = Gf(x), ht = (x * FH(y) - y * h) / (x - y),
           at = (x * FA(y) - y * a) / (x - y);
    double br = 3 * h + 23. / 4 * a + 3. / 4 * g + (h - a) / (2 * x) +
                (1 - 4 * sw2) / (8 * sw2) * ((5 - t2 + (1 - t2) / (2 * x)) * ht + (7 - 3 * t2 - (1 - t2) / (2 * x)) * at + 1.5 * (a + g));
    K[p] += cfg.alpha / (16 * PI * PI * PI * V) * (p ? z->cba : z->sba) * br;
    for (int k = 0; k < 2; k++) K[p] += cfg.alpha * V / (16 * PI * PI * PI * mp2) * z->g[p][k] * F2(SQ(z->mc[k]) / mp2);
  }
}
/* The H+ W- gamma diagrams, arXiv:1502.04199, Eqs. (22)-(24). A_L[J][I] = c conj(D[I][J])/m_I and A_R[J][I] = c
 * D[J][I]/m_I. */
static double hw_kernel(const Model *z) {
  double W = SQ(cfg.MW), t = SQ(cfg.m_t), b = SQ(cfg.m_b), sum = 0;
#define DG(q) (lr((q) / W, y) - lr((q) / H, y)) /* difference of the k^2 integrals for W and h_k+ */
  for (int k = 0; k < 2; k++) {
    double H = SQ(z->mc[k]), s = 0, uk = z->UD[k];
    for (int i = 0; i < NX; i++) {
      double x = qx[i], r = qy[i], y = x * r,
             f = -(2 * x - r) / 3 * z->tb * (b * y + t * x * (1 + x)) * DG(t * x + b * r) * 6 * uk * uk / V;
      for (int p = 0; p < 2; p++) {
        double m2 = SQ(z->m[p]), q2 = p ? -z->sba : z->cba;
        f += uk * uk * z->sba * z->cba * (p ? -1 : 1) / V * x * x * ((H + W - m2) * r - 4 * W) * DG(W * x + m2 * r);
        for (int j = 0; j < 2; j++) {
          double lam = z->UD[k] * (z->tri[p][0] * z->UD[j] + z->tri[p][2] * z->US[j]) +
                       z->US[k] * (z->tri[p][2] * z->UD[j] + z->tri[p][1] * z->US[j]);
          f -= V * q2 * uk * lam * z->UD[j] * x * x * r * DG(SQ(z->mc[j]) * x + m2 * r);
        }
      }
      s += qw[i] * f;
    }
    sum += s / (H - W);
  }
#undef DG
  return cfg.alpha / (128 * M_SQRT2 * PI * PI * PI * cfg.sw2) * sum;
}

/* Photon monopole a[X] and Z penguin zp[X] for mu -> e at zero momentum. The columns *_flip give the rates with the
 * opposite sign of the charged-scalar monopole, which is what the code generated by SARAH 4.15.4 has. */
static double Zf(double m2, double a, double b, double Q2) { /* int dw w int dt ln(D/Q2), D between (1-w) m2 + w a and (1-w) m2 + w b */
  double r = 0;
  for (int i = 0; i < NX; i++) {
    double u = qy[i] * m2 + qx[i] * a, v = qy[i] * m2 + qx[i] * b, t = (v - u) / u;
    r += qw[i] * qx[i] * (log(u / Q2) + (fabs(t) < 1e-4 ? t / 2 - t * t / 6 : (1 + 1 / t) * log(v / u) - 1));
  }
  return r;
}
static double Zm(double m2, double a) {
  double r = m2 / a, u = r - 1;
  return fabs(u) < 1e-3 ? -r * (.5 - u / 3 + u * u / 4) : -r * (u - log(r)) / (u * u);
}
static double monopole(double m2, double M2) {
  double r = 0;
  for (int i = 0; i < NX; i++) {
    double D = qx[i] * m2 + qy[i] * M2, x = qx[i];
    r += qw[i] * x * x * x * (1 / D + m2 / (2 * D * D));
  }
  return r / 3;
}
static void penguins(const Model *z, cplx an[2], cplx ac[2], cplx zp[2]) {
  double gl[2] = {cfg.sw2 - .5, cfg.sw2}, Q2 = SQ(z->m[1]), q2[3] = {z->cba, -z->sba, 0};
  const int J = E_, I_ = MU;
  cplx DD = dd(z->D, J, I_), FF = dd(z->F, J, I_);
  an[0] = an[1] = ac[0] = ac[1] = zp[0] = zp[1] = 0;
  for (int n = 0; n < 3; n++)
    for (int k = 0; k < 3; k++) {
      double m2 = SQ(ML[n]), M2 = SQ(z->m[k]);
      cplx a[2] = {z->L[k][J][n], conj(z->L[k][n][J])};
      if (a[0] == 0 && a[1] == 0) continue;
      double s = monopole(m2, M2), F = Zf(m2, M2, M2, Q2) - Zm(m2, M2);
      for (int x = 0; x < 2; x++) {
        cplx b = x ? z->L[k][n][I_] : conj(z->L[k][I_][n]);
        an[x] -= K16 * s * a[x] * b;
        zp[x] -= K16 * a[x] * b * (gl[!x] - gl[x]) * F;
      }
      for (int l = 0; l < 3; l++) { /* A-h, A-H current */
        cplx g = k == 2 && l < 2 ? .5 * I * q2[l] : l == 2 && k < 2 ? -.5 * I * q2[k] : 0;
        if (g != 0) {
          double f = Zf(m2, M2, SQ(z->m[l]), Q2);
          for (int x = 0; x < 2; x++) zp[x] -= K16 * g * a[x] * (x ? z->L[l][n][I_] : conj(z->L[l][I_][n])) * f;
        }
      }
    }
  for (int k = 0; k < 2; k++) {
    double M2 = SQ(z->mc[k]);
    ac[0] -= K16 * SQ(z->US[k]) * FF / (18 * M2);
    ac[1] -= K16 * SQ(z->UD[k]) * DD / (18 * M2);
    for (int l = 0; l < 2; l++) {
      double gC = (k == l) * cfg.sw2 - .5 * z->UD[k] * z->UD[l], f = Zf(0, M2, SQ(z->mc[l]), Q2);
      zp[0] -= K16 * z->US[k] * z->US[l] * FF * (gC + (k == l) * (-.5 - gl[0])) * f;
      zp[1] -= K16 * z->UD[k] * z->UD[l] * DD * (gC + (k == l) * (.5 - gl[1])) * f;
    }
  }
}
static cplx vpeng(cplx a, cplx zx, double q, double t3, int Y) {
  return E2 * q * a - 4 * M_SQRT2 * cfg.GF * zx * ((Y ? 0 : t3) - q * cfg.sw2);
}

/* Higgs penguins: the mu -> e couplings dL[p][X] of h, H and A induced at one loop, to be added to L = -phi_p ebar
 * (Lambda P_R + Lambda^dagger P_L) mu. They are MS-bar couplings at Q0, where the texture zeros are imposed, at zero
 * momentum transfer and to first order in the external masses. Gauge and Goldstone bosons do not contribute, because
 * they couple diagonally in flavour and D[e][mu] = D[mu][e] = 0. */
static double c0_int(double a, double b, double c) { /* -int_0^inf dt t / [(t+a)(t+b)(t+c)], t = lo x/(1-x) */
  double r = 0, lo = fmax(b, c);
  for (int i = 0; i < NX; i++) {
    double x = lo * qx[i], y = qy[i];
    r -= qw[i] * lo * x / ((x + a * y) * (x + b * y) * (x + c * y));
  }
  return r;
}
static double c1_int(double a, double b, double c) { /* -1/2 int_0^inf dt t^2 / [(t+a)(t+b)^2(t+c)] */
  double r = 0, lo = fmax(b, c);
  for (int i = 0; i < NX; i++) {
    double x = lo * qx[i], y = qy[i], d = x + b * y;
    r -= .5 * qw[i] * lo * x * x / ((x + a * y) * d * d * (x + c * y));
  }
  return r;
}
static void two_point(double m2, double M2, double Q2, double *b0, double *b1) { /* -int dx {1, x} ln(D/Q2), D = (1-x) m2 + x M2 */
  *b0 = *b1 = 0;
  for (int i = 0; i < NX; i++) {
    double l = qw[i] * log((qy[i] * m2 + qx[i] * M2) / Q2);
    *b0 -= l;
    *b1 -= qx[i] * l;
  }
}
static void higgs_vertex(const Model *z, double Q2, cplx dL[3][2]) {
  double M2[3], m2[3], T[3][3][3] = {{{0}}}, q[2][2] = {{z->sba, z->cba}, {z->cba, -z->sba}}, l345 = z->l3 + z->l4 + z->l5,
                       C[2][2][2] = {{{3 * z->lam1, 3 * z->l6}, {3 * z->l6, l345}}, {{3 * z->l6, l345}, {l345, 3 * z->l7}}};
  Mat G[3], dM = {{0}}, KL = {{0}}, KR = {{0}}, dV[3];
  memset(dV, 0, sizeof dV);
  for (int k = 0; k < 3; k++) {
    M2[k] = SQ(z->m[k]);
    m2[k] = SQ(ML[k]);
    dag(z->L[k], G[k]);
  }
  for (int a = 0; a < 2; a++) { /* cubic couplings d^3V/dphi^3 */
    T[a][2][2] = T[2][a][2] = T[2][2][a] = V * (q[a][0] * (z->l3 + z->l4 - z->l5) + q[a][1] * z->l7);
    for (int b = 0; b < 2; b++)
      for (int c = 0; c < 2; c++)
        for (int i = 0; i < 8; i++) T[a][b][c] += V * q[a][i >> 2] * q[b][i >> 1 & 1] * q[c][i & 1] * C[i >> 2][i >> 1 & 1][i & 1];
  }
  double B0[3][3], B1[3][3], b0;
  for (int k = 0; k < 3; k++)
    for (int b = 0; b < 3; b++) two_point(m2[k], M2[b], Q2, &B0[k][b], &B1[k][b]);
  for (int b = 0; b < 3; b++)
    for (int k = 0; k < 3; k++) {
      const cplx(*L)[3] = z->L[b];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
          dM[i][j] -= K16 * ML[k] * B0[k][b] * L[i][k] * L[k][j];
          KL[i][j] += K16 * B1[k][b] * L[i][k] * G[b][k][j];
          KR[i][j] += K16 * B1[k][b] * G[b][i][k] * L[k][j];
        }
      for (int n = 0; n < 3; n++) { /* phi_a on the lepton line; n = outgoing side */
        double c0 = c0_int(M2[b], m2[k], m2[n]), i2 = B0[n][b] + m2[k] * c0;
        for (int a = 0; a < 3; a++) {
          cplx x = -K16 * (i2 * G[a][n][k] + c0 * ML[n] * ML[k] * z->L[a][n][k]);
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) dV[a][i][j] += x * L[i][n] * L[k][j];
        }
      }
      for (int c = 0; c < 3; c++) { /* phi_a on the scalar line; c = outgoing side */
        double c0 = c0_int(m2[k], M2[b], M2[c]), cb = c1_int(m2[k], M2[b], M2[c]), cc = c1_int(m2[k], M2[c], M2[b]);
        for (int a = 0; a < 3; a++)
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
              dV[a][i][j] -=
                  K16 * T[a][b][c] *
                  (ML[k] * c0 * z->L[c][i][k] * L[k][j] + ML[j] * cb * z->L[c][i][k] * G[b][k][j] + ML[i] * cc * G[c][i][k] * L[k][j]);
      }
    }
  for (int k = 0; k < 2; k++) { /* charged scalars and massless neutrinos */
    double Mk = SQ(z->mc[k]);
    two_point(0, Mk, Q2, &b0, &B1[0][0]);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        KL[i][j] += K16 * B1[0][0] * SQ(z->US[k]) * dd(z->F, i, j);
        KR[i][j] += K16 * B1[0][0] * SQ(z->UD[k]) * dd(z->D, i, j);
        for (int l = 0; l < 2; l++) {
          double Ml = SQ(z->mc[l]), cb = c1_int(0, Mk, Ml), cc = c1_int(0, Ml, Mk);
          for (int a = 0; a < 2; a++) {
            double t = V * (z->UD[k] * (z->tri[a][0] * z->UD[l] + z->tri[a][2] * z->US[l]) +
                            z->US[k] * (z->tri[a][2] * z->UD[l] + z->tri[a][1] * z->US[l]));
            dV[a][i][j] -=
                K16 * t * (ML[j] * cb * z->US[k] * z->US[l] * dd(z->F, i, j) + ML[i] * cc * z->UD[k] * z->UD[l] * dd(z->D, i, j));
          }
        }
      }
  }
  /* back to canonical kinetic terms and a diagonal mass matrix: e_L -> (1 - KL/2 + aL) e_L, e_R -> (1 - KR/2 + aR) e_R */
  Mat aL = {{0}}, aR = {{0}}, Mp;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) Mp[i][j] = dM[i][j] - .5 * (KL[i][j] * ML[j] + ML[i] * KR[i][j]);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      if (i != j) {
        aL[i][j] = (Mp[i][j] * ML[j] + ML[i] * conj(Mp[j][i])) / (m2[j] - m2[i]);
        aR[i][j] = (ML[i] * Mp[i][j] + ML[j] * conj(Mp[j][i])) / (m2[j] - m2[i]);
      }
  for (int a = 0; a < 3; a++)
    for (int X = 0; X < 2; X++) {
      int i = X ? E_ : MU, j = X ? MU : E_;
      cplx t = dV[a][i][j];
      for (int k = 0; k < 3; k++) t += z->L[a][i][k] * (aR[k][j] - .5 * KR[k][j]) - (aL[i][k] + .5 * KL[i][k]) * z->L[a][k][j];
      dL[a][X] = X ? t : conj(t);
    }
}

/* Four-lepton operators S[X][Y] (lJ P_X lI)(lB P_Y lC), and V[X][Y] with gamma matrices, from boxes and tree-level
 * exchange. */
typedef struct {
  cplx S[2][2], V[2][2], A[2];
} Ops;
static void boxes(const Model *z, int J, int I_, int B, int C, Ops *o) {
  Mat G[3][2];
  double M2[3], lo = 0;
  for (int k = 0; k < 3; k++) {
    dag(z->L[k], G[k][0]);
    memcpy(G[k][1], z->L[k], sizeof(Mat));
    M2[k] = SQ(z->m[k]);
    lo = fmax(lo, M2[k]);
  }
  static __thread double Iv[3][3][3][3], Is[3][3][3][3];
  memset(Iv, 0, sizeof Iv);
  memset(Is, 0, sizeof Is);
  for (int i = 0; i < NX; i++) { /* int dt t^p / prod(t + m^2), t = lo x/(1-x) */
    double x = lo * qx[i], y = qy[i], pf[3], ps[3];
    for (int k = 0; k < 3; k++) {
      pf[k] = 1 / (x + SQ(ML[k]) * y);
      ps[k] = 1 / (x + M2[k] * y);
    }
    for (int k = 0; k < 3; k++)
      for (int n = k; n < 3; n++)
        for (int a = 0; a < 3; a++)
          for (int b = a; b < 3; b++) {
            double w = qw[i] * lo * x * pf[k] * pf[n] * ps[a] * ps[b];
            Iv[k][n][a][b] += w * x;
            Is[k][n][a][b] += w * y;
          }
  }
  for (int k = 0; k < 3; k++)
    for (int n = 0; n < 3; n++)
      for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++) {
          int k0 = k < n ? k : n, n0 = k < n ? n : k, a0 = a < b ? a : b, b0 = a < b ? b : a;
          double iv = K16 / 4 * Iv[k0][n0][a0][b0], is = K16 * ML[k] * ML[n] * Is[k0][n0][a0][b0];
          for (int X = 0; X < 2; X++) {
            cplx lv = G[b][!X][J][k] * G[a][X][k][I_], ls = G[b][X][J][k] * G[a][X][k][I_];
            for (int Y = 0; Y < 2; Y++) {
              o->V[X][Y] += iv * lv * (G[b][!Y][B][n] * G[a][Y][n][C] - G[a][!Y][B][n] * G[b][Y][n][C]);
              o->S[X][Y] += is * ls * (G[b][Y][B][n] * G[a][Y][n][C] + G[a][Y][B][n] * G[b][Y][n][C]);
            }
          }
        }
  cplx P[2] = {dd(z->F, J, I_), dd(z->D, J, I_)}, Q[2] = {dd(z->F, B, C), dd(z->D, B, C)};
  const double *U[2] = {z->US, z->UD};
  for (int a = 0; a < 2; a++)
    for (int b = 0; b < 2; b++)
      for (int X = 0; X < 2; X++)
        for (int Y = 0; Y < 2; Y++)
          o->V[X][Y] -= K16 / 4 * lr(SQ(z->mc[a]), SQ(z->mc[b])) * U[X][a] * U[X][b] * U[Y][a] * U[Y][b] * P[X] * Q[Y];
}
static void tree(const Model *z, int J, int I_, int B, int C, Ops *o) {
  for (int p = 0; p < 3; p++)
    for (int X = 0; X < 2; X++)
      for (int Y = 0; Y < 2; Y++)
        o->S[X][Y] += (X ? z->L[p][J][I_] : conj(z->L[p][I_][J])) * (Y ? z->L[p][B][C] : conj(z->L[p][C][B])) / SQ(z->m[p]);
}

/* Decays l_I -> l_a l_b anti-l_c. The rate is c^dagger G c for the coefficients c of the 10 operators (S, V, dipole).
 * G is the phase-space integral of the spinor amplitudes, with both orderings of the identical leptons. It depends
 * only on the lepton masses, so it is computed once. */
#define NOP 10
typedef struct {
  int i, a, b, c;
  cplx G[2 * NOP][2 * NOP];
} Channel;
static Channel ch3[3] = {{MU, E_, E_, E_, {{0}}}, {TAU, MU, MU, MU, {{0}}}, {TAU, E_, MU, MU, {{0}}}};
typedef cplx Spinor[4];
static const int pau[3][2] = {{1, 0}, {1, 0}, {0, 1}};
static void sigv(int k, const cplx *a, cplx *r) {
  const cplx f[3][2] = {{1, 1}, {-I, I}, {1, -1}};
  r[0] = f[k][0] * a[pau[k][0]];
  r[1] = f[k][1] * a[pau[k][1]];
}
static void gam(int mu, const cplx *s, cplx *r) { /* Dirac representation */
  if (!mu) {
    r[0] = s[0];
    r[1] = s[1];
    r[2] = -s[2];
    r[3] = -s[3];
    return;
  }
  sigv(mu - 1, s + 2, r);
  cplx t[2];
  sigv(mu - 1, s, t);
  r[2] = -t[0];
  r[3] = -t[1];
}
static void proj(int X, const cplx *s, cplx *r) {
  for (int i = 0; i < 4; i++) r[i] = .5 * (s[i] + (X ? 1 : -1) * s[(i + 2) % 4]);
}
static void spinors(const double *p, double m, Spinor u[2], Spinor v[2]) {
  double N = sqrt(p[0] + m);
  for (int s = 0; s < 2; s++) {
    cplx chi[2] = {s == 0, s == 1}, l[2] = {0, 0}, t[2];
    for (int k = 0; k < 3; k++) {
      sigv(k, chi, t);
      l[0] += p[k + 1] * t[0] / N;
      l[1] += p[k + 1] * t[1] / N;
    }
    for (int i = 0; i < 2; i++) {
      u[s][i] = N * chi[i];
      u[s][i + 2] = l[i];
      if (v) {
        v[s][i] = l[i];
        v[s][i + 2] = N * chi[i];
      }
    }
  }
}
static cplx bar(const cplx *a, const cplx *b) { return conj(a[0]) * b[0] + conj(a[1]) * b[1] - conj(a[2]) * b[2] - conj(a[3]) * b[3]; }
static void direct(const double *p1, const double *p2, const double *p3, double m1, double m2, double m3,
                   cplx T[NOP][2][2][2][2]) { /* [op][s_I][s1][s2][s3], m_I = 1 */
  static const double met[4] = {1, -1, -1, -1};
  const double pi[4] = {1, 0, 0, 0};
  Spinor u[2], u1[2], u2[2], x[2], v[2];
  spinors(pi, 1, u, NULL);
  spinors(p1, m1, u1, NULL);
  spinors(p2, m2, u2, NULL);
  spinors(p3, m3, x, v);
  cplx s1[2][2][2], s2[2][2][2], v1[4][2][2][2], v2[4][2][2][2], d1[4][2][2][2];
  double q[4], q2 = 0; /* [mu][X][s_out][s_in] */
  for (int i = 0; i < 4; i++) {
    q[i] = -(p2[i] + p3[i]);
    q2 += met[i] * q[i] * q[i];
  }
  for (int X = 0; X < 2; X++)
    for (int s = 0; s < 2; s++) {
      Spinor a, b, g, sl = {0};
      proj(X, u[s], a);
      proj(X, v[s], b);
      for (int i = 0; i < 4; i++) {
        gam(i, a, g);
        for (int k = 0; k < 4; k++) sl[k] += met[i] * q[i] * g[k];
      }
      for (int r = 0; r < 2; r++) {
        s1[X][r][s] = bar(u1[r], a);
        s2[X][r][s] = bar(u2[r], b);
      }
      for (int i = 0; i < 4; i++) {
        gam(i, a, g);
        for (int r = 0; r < 2; r++) v1[i][X][r][s] = bar(u1[r], g);
        gam(i, sl, g);
        for (int r = 0; r < 2; r++) d1[i][X][r][s] = q[i] * s1[X][r][s] - bar(u1[r], g); /* i sigma^{mu nu} q_nu = q^mu - gamma^mu qslash */
        gam(i, b, g);
        for (int r = 0; r < 2; r++) v2[i][X][r][s] = met[i] * bar(u2[r], g);
      }
    }
  for (int a = 0; a < 2; a++)
    for (int b = 0; b < 2; b++)
      for (int c = 0; c < 2; c++)
        for (int d = 0; d < 2; d++)
          for (int X = 0; X < 2; X++) {
            cplx D = 0;
            for (int Y = 0; Y < 2; Y++) {
              cplx t = 0;
              for (int i = 0; i < 4; i++) {
                t += v1[i][X][b][a] * v2[i][Y][c][d];
                D += d1[i][X][b][a] * v2[i][Y][c][d];
              }
              T[2 * X + Y][a][b][c][d] = s1[X][b][a] * s2[Y][c][d];
              T[4 + 2 * X + Y][a][b][c][d] = t;
            }
            T[8 + X][a][b][c][d] = E2 * D / q2;
          }
}
static double kal(double a, double b, double c) { return SQ(a - b - c) - 4 * b * c; }
static int panels(double lo, double hi, double *x, double *w) { /* 8 geometric panels towards each end, 6 Gauss points each */
  static const double g[3] = {.2386191860831969, .6612093864662645, .9324695142031521},
                      h[3] = {.4679139345726910, .3607615730481386, .1713244923791704};
  double e[17];
  int n = 0;
  e[8] = .5;
  e[0] = 0;
  e[16] = 1;
  for (int i = 1; i < 8; i++) {
    e[i] = .5 * pow(10, -.75 * (8 - i));
    e[16 - i] = 1 - e[i];
  }
  for (int i = 0; i < 16; i++)
    for (int k = 0; k < 6; k++) {
      double d = e[i + 1] - e[i];
      x[n] = lo + (hi - lo) * (e[i] + d * .5 * (1 + (k < 3 ? -g[k] : g[k - 3])));
      w[n++] = (hi - lo) * d / 2 * h[k % 3];
    }
  return n;
}
void lfv_init(void) {
  for (int n = 0; n < 3; n++) {
    Channel *C = &ch3[n];
    double M = ML[C->i], a = ML[C->a] / M, b = ML[C->b] / M, c = ML[C->c] / M, xs[96], wx[96], ys[96], wy[96];
    static cplx T[2][NOP][2][2][2][2];
    int N = panels(SQ(b + c), SQ(1 - a), xs, wx);
    for (int i = 0; i < N; i++) {
      double x = xs[i], E1 = (1 - a * a - x) / (2 * sqrt(x)), E3 = (x + c * c - b * b) / (2 * sqrt(x)),
             k1 = sqrt(fmax(0, kal(1, a * a, x))) / (2 * sqrt(x)), k3 = sqrt(fmax(0, kal(x, b * b, c * c))) / (2 * sqrt(x));
      panels(a * a + c * c + 2 * (E1 * E3 - k1 * k3), a * a + c * c + 2 * (E1 * E3 + k1 * k3), ys, wy);
      for (int j = 0; j < N; j++) {
        double y = ys[j], s12 = 1 + a * a + b * b + c * c - x - y, e1 = (1 + a * a - x) / 2, e2 = (1 + b * b - y) / 2,
               e3 = (1 + c * c - s12) / 2;
        double pz = sqrt(fmax(0, e1 * e1 - a * a)), pn = sqrt(fmax(0, e2 * e2 - b * b)),
               co = fmax(-1, fmin(1, (2 * e1 * e2 - s12 + a * a + b * b) / (2 * pz * pn))), sn = sqrt(1 - co * co);
        double p1[4] = {e1, 0, 0, pz}, p2[4] = {e2, pn * sn, 0, pn * co}, p3[4] = {e3, -pn * sn, 0, -pz - pn * co};
        direct(p1, p2, p3, a, b, c, T[0]);
        direct(p2, p1, p3, b, a, c, T[1]);
        cplx f[2 * NOP][16];
        for (int k = 0; k < NOP; k++)
          for (int s = 0; s < 16; s++) {
            f[k][s] = T[0][k][s >> 3][s >> 2 & 1][s >> 1 & 1][s & 1];
            f[NOP + k][s] = -T[1][k][s >> 3][s >> 1 & 1][s >> 2 & 1][s & 1];
          }
        for (int k = 0; k < 2 * NOP; k++)
          for (int l = 0; l <= k; l++) {
            cplx t = 0;
            for (int s = 0; s < 16; s++) t += f[k][s] * conj(f[l][s]);
            C->G[k][l] += wx[i] * wy[j] * t;
          }
      }
    }
    double w = pow(M, 5) / (256 * PI * PI * PI) / 2 / (C->a == C->b ? 2 : 1) /
               (C->i == MU ? SQ(cfg.GF) * pow(M, 5) / (192 * PI * PI * PI) : cfg.tau_width);
    for (int k = 0; k < 2 * NOP; k++)
      for (int l = 0; l <= k; l++) {
        C->G[k][l] *= w;
        C->G[l][k] = conj(C->G[k][l]);
      }
  }
}
static double three_body(const Channel *C, const Ops *d, const Ops *e) {
  cplx c[2 * NOP];
  const Ops *o[2] = {d, e};
  double r = 0;
  for (int k = 0; k < 2; k++) {
    for (int i = 0; i < 4; i++) {
      c[NOP * k + i] = o[k]->S[i >> 1][i & 1];
      c[NOP * k + 4 + i] = o[k]->V[i >> 1][i & 1];
    }
    c[NOP * k + 8] = o[k]->A[0];
    c[NOP * k + 9] = o[k]->A[1];
  }
  for (int k = 0; k < 2 * NOP; k++)
    for (int l = 0; l < 2 * NOP; l++) r += creal(c[k] * C->G[k][l] * conj(c[l]));
  return r;
}

/* Coherent mu-e conversion with the overlap integrals of hep-ph/0203110 (method 1). */
/* sN[X] is the coefficient of (ebar P_X mu)(Nbar N), the same for protons and neutrons. fN = 2/9 + 7/9 (fu + fd +
 * fs), where 2/9 comes from the heavy quarks. */
static void scalar_nucleon(const Model *z, const cplx dL[3][2], cplx sN[2]) {
  const double fN = .30, mN = .939, k[2] = {z->sba - z->tb * z->cba, z->cba + z->tb * z->sba};
  for (int X = 0; X < 2; X++)
    sN[X] = fN * mN / V * (k[0] * dL[0][X] / SQ(z->m[0]) + k[1] * dL[1][X] / SQ(z->m[1])); /* A: no coherent part */
}
static const double cap[2] = {.7054e6, 13.07e6}; /* capture rates in Al and Au, 1/s */
static double conv_norm(int gold) { return 2 * SQ(cfg.GF) * pow(ML[MU], 5) / (cap[gold] * 6.582119569e-25); }
static cplx conv_amp(int X, const cplx A[2], const cplx a[2], const cplx zp[2], const cplx sN[2], int gold) {
  static const double Vp[2] = {.0161, .0974}, Vn[2] = {.0173, .146}, S[2] = {.0155 + .0167, .0614 + .0918}, D[2] = {.0362, .189};
  cplx u = (vpeng(a[X], zp[X], 2. / 3, .5, 0) + vpeng(a[X], zp[X], 2. / 3, .5, 1)) / 2,
       d = (vpeng(a[X], zp[X], -1. / 3, -.5, 0) + vpeng(a[X], zp[X], -1. / 3, -.5, 1)) / 2;
  return sqrt(E2) / (4 * M_SQRT2 * cfg.GF) * A[!X] * D[gold] -
         M_SQRT2 / cfg.GF * ((2 * u + d) * Vp[gold] + (u + 2 * d) * Vn[gold] + sN[!X] * S[gold]);
}
static double conversion(const cplx A[2], const cplx a[2], const cplx zp[2], const cplx sN[2], int gold) {
  double r = 0;
  for (int X = 0; X < 2; X++) r += SQ(cabs(conv_amp(X, A, a, zp, sN, gold)));
  return conv_norm(gold) * r;
}
double conversion_terms(const Model *z, int gold, cplx T[2][NTERMS]) {
  cplx A[2] = {0, 0}, an[2], ac[2], zp[2], dL[3][2], sN[2], o[2] = {0, 0};
  for (int p = 0; p < 3; p++) neutral_dipole(z->L[p], z->m[p], E_, MU, A);
  charged_dipole(z, E_, MU, A);
  penguins(z, an, ac, zp);
  higgs_vertex(z, SQ(heaviest(z)), dL);
  scalar_nucleon(z, dL, sN);
  for (int X = 0; X < 2; X++) {
    T[X][0] = conv_amp(X, A, o, o, o, gold);
    T[X][1] = conv_amp(X, o, an, o, o, gold);
    T[X][2] = conv_amp(X, o, ac, o, o, gold);
    T[X][3] = conv_amp(X, o, o, zp, o, gold);
    T[X][4] = conv_amp(X, o, o, o, sN, gold);
  }
  return conv_norm(gold);
}

static double br_rad(const cplx A[2], double brl) {
  return brl * 48 * PI * PI * PI * cfg.alpha / SQ(cfg.GF) * (SQ(cabs(A[0])) + SQ(cabs(A[1])));
}
void lfv(const Model *z, Out *o) {
  /* No two-loop terms in mu -> e gamma: they are proportional to L[e][mu] or D[e][mu], which are zero in this
   * texture. */
  cplx nA[3][2] = {{0}}, A[2] = {0, 0}, HA[2];
  double nH, nA2;
  for (int p = 0; p < 3; p++) neutral_dipole(z->L[p], z->m[p], E_, MU, nA[p]);
  charged_dipole(z, E_, MU, A);
  for (int x = 0; x < 2; x++) {
    HA[x] = nA[1][x] + nA[2][x];
    A[x] += nA[0][x] + HA[x];
  }
  nH = hypot(cabs(nA[1][0]), cabs(nA[1][1]));
  nA2 = hypot(cabs(nA[2][0]), cabs(nA[2][1]));
  o->mu_e_g = br_rad(A, 1);
  o->mu_e_g_HA = br_rad(HA, 1);
  o->R_HA = hypot(cabs(HA[0]), cabs(HA[1])) / (nH + nA2);
  /* mu -> 3e and conversion */
  cplx an[2], ac[2], zp[2];
  penguins(z, an, ac, zp);
  Ops b = {0};
  boxes(z, E_, MU, E_, E_, &b);
  cplx dL[3][2], sN[2];
  higgs_vertex(z, SQ(heaviest(z)), dL);
  scalar_nucleon(z, dL, sN);
  for (int p = 0; p < 3; p++)
    for (int X = 0; X < 2; X++)
      for (int Y = 0; Y < 2; Y++) b.S[X][Y] += dL[p][X] * (Y ? z->L[p][E_][E_] : conj(z->L[p][E_][E_])) / SQ(z->m[p]);
  for (int f = 0; f < 2; f++) {
    cplx a[2] = {an[0] + (f ? -1 : 1) * ac[0], an[1] + (f ? -1 : 1) * ac[1]};
    Ops q = b;
    for (int X = 0; X < 2; X++)
      for (int Y = 0; Y < 2; Y++) q.V[X][Y] += vpeng(a[X], zp[X], -1, -.5, Y);
    if (!f) o->mu_3e_contact = three_body(&ch3[0], &q, &q);
    q.A[0] = A[0];
    q.A[1] = A[1];
    *(f ? &o->mu_3e_flip : &o->mu_3e) = three_body(&ch3[0], &q, &q);
    *(f ? &o->CR_Au_flip : &o->CR_Au) = conversion(A, a, zp, sN, 1);
    if (!f) {
      o->CR_Al = conversion(A, a, zp, sN, 0);
      Ops d = {0};
      d.A[0] = A[0];
      d.A[1] = A[1];
      o->mu_3e_dipole = three_body(&ch3[0], &d, &d);
    }
  }
  /* tau -> l gamma, tau -> 3l and the moments of e and mu. The SM Higgs contribution is subtracted from the moments. */
  cplx K[3], Ks[3], At[2][2];
  bz_kernels(z, z->L, K);
  double hw = hw_kernel(z), brl[2] = {cfg.br_tau_e, cfg.br_tau_mu};
  for (int j = 0; j < 2; j++) {
    cplx B[2] = {0, 0}, H[2] = {hw * conj(z->D[TAU][j]) / ML[TAU], hw * z->D[j][TAU] / ML[TAU]};
    double r[2];
    for (int p = 0; p < 3; p++) {
      neutral_dipole(z->L[p], z->m[p], j, TAU, B);
      B[0] += conj(z->L[p][TAU][j] * K[p]) / ML[TAU];
      B[1] += z->L[p][j][TAU] * K[p] / ML[TAU];
    }
    charged_dipole(z, j, TAU, B);
    for (int x = 0; x < 2; x++) {
      cplx m[2] = {B[0] - H[0], B[1] - H[1]};
      At[j][x] = B[x] + H[x];
      r[0] = br_rad(m, brl[j]);
    }
    r[1] = br_rad(At[j], brl[j]);
    *(j ? &o->tau_mu_g : &o->tau_e_g) = r[1];
    if (!j) {
      o->tau_e_g_xi0 = br_rad(B, brl[j]);
      o->tau_e_g_xim1 = r[0];
    }
    *(j ? &o->tau_mu_g_ximax : &o->tau_e_g_ximax) = fmax(r[0], r[1]); /* convex in xi: the maximum over [-1,1] is at an end */
  }
  Ops d = {0}, e = {0};
  tree(z, MU, TAU, MU, MU, &d);
  boxes(z, MU, TAU, MU, MU, &d);
  d.A[0] = At[1][0];
  d.A[1] = At[1][1];
  o->tau_3mu = three_body(&ch3[1], &d, &d);
  memset(&d, 0, sizeof d);
  tree(z, E_, TAU, MU, MU, &d);
  boxes(z, E_, TAU, MU, MU, &d);
  d.A[0] = At[0][0];
  d.A[1] = At[0][1];
  tree(z, MU, TAU, E_, MU, &e);
  boxes(z, MU, TAU, E_, MU, &e);
  o->tau_e2mu = three_body(&ch3[2], &d, &e);

  Model s = *z;
  memset(s.L, 0, sizeof s.L);
  memset(s.g, 0, sizeof s.g);
  for (int i = 0; i < 3; i++) s.L[0][i][i] = ML[i] / V;
  s.sba = 1;
  s.cba = 0;
  bz_kernels(&s, s.L, Ks);
  for (int l = 0; l < 2; l++) {
    cplx B[2] = {hw * conj(z->D[l][l]) / ML[l], hw * z->D[l][l] / ML[l]}, S[2] = {0, 0};
    for (int p = 0; p < 3; p++) {
      neutral_dipole(z->L[p], z->m[p], l, l, B);
      B[0] += conj(z->L[p][l][l] * K[p]) / ML[l];
      B[1] += z->L[p][l][l] * K[p] / ML[l];
    }
    charged_dipole(z, l, l, B);
    neutral_dipole(s.L[0], s.m[0], l, l, S);
    S[0] += conj(s.L[0][l][l] * Ks[0]) / ML[l];
    S[1] += s.L[0][l][l] * Ks[0] / ML[l];
    cplx L = B[0] - S[0], R = B[1] - S[1];
    double a = SQ(ML[l]) * creal(L + R), dm = ML[l] * cimag(R - L) / 2 * 1.973269804e-14; /* e cm */
    if (l) {
      o->da_mu = a;
      o->d_mu = dm;
    } else {
      o->da_e = a;
      o->d_e = dm;
    }
  }
  o->chi2_amu = SQ((o->da_mu - cfg.damu) / cfg.s_damu);
}
