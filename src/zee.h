/* Zee model with the lepton-Yukawa texture of Herrero-Garcia et al. (arXiv:1701.05345). Masses are in GeV; neutrino
 * masses are in eV unless a comment says otherwise. All the physics is in this directory. */
#ifndef ZEE_H
#define ZEE_H
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "higgstools.h"
typedef double complex cplx;
#define PI M_PI
#define SQ(x) ((x) * (x))
enum { NO, IO };
enum { E_, MU, TAU };

/* every key must appear exactly once in the config file; config/inputs.cfg explains them */
#define CONFIG(X)                                                                                                                          \
  X(m_e)                                                                                                                                   \
  X(m_mu)                                                                                                                                  \
  X(m_tau) X(m_h) X(GF) X(v) X(alpha) X(MW) X(MZ) X(sw2) X(alpha_MZ) X(m_t) X(m_b) X(mt_mt) X(Gamma_t) X(Gamma_h) X(tau_width) X(br_tau_e) \
      X(br_tau_mu) X(m_B) X(S) X(T) X(U) X(sS) X(sT) X(sU) X(rST) X(rSU) X(rTU) X(gtau_gmu) X(gtau_ge) X(s_gtau_gmu) X(s_gtau_ge)          \
          X(r_univ) X(damu) X(s_damu) X(bsg_sm) X(bsg_c7) X(bsg_c8) X(bsg_min) X(bsg_max) X(dmbs_min) X(dmbs_max) X(btaunu_min)            \
              X(btaunu_max) X(lim_mu_e_g) X(lim_tau_mu_g) X(lim_tau_e_g) X(lim_mu_3e) X(lim_tau_3mu) X(lim_tau_e2mu) X(lim_CR_Au)          \
                  X(lim_h_mutau) X(lim_h_etau) X(lim_d_e) X(lim_d_mu) X(lim_da_e) X(lim_m_beta) X(lim_sum_mnu) X(Q_sm) X(gp_sm) X(g_sm)    \
                      X(gs_sm) X(yt_sm) X(mb_run) X(log10_ceiling) X(lgL_checks) X(max_ratio) X(max_eps_loop) X(lim_chi2_NO)               \
                          X(lim_chi2_IO) X(lim_HS) X(scan_lfv) X(draw_chi2) X(s12_lo) X(s12_hi) X(s13_lo) X(s13_hi) X(s23_lo) X(s23_hi)    \
                              X(dm21_lo) X(dm21_hi) X(dm3l_lo) X(dm3l_hi) X(ml_max_NO) X(ml_max_IO) X(tb_min) X(tb_max) X(m_max)           \
                                  X(lam4_max) X(lam5_max) X(lam6_max) X(Y_et_max) X(Rgg_min) X(Rgg_max) X(opt_generations) X(opt_test)     \
                                      X(opt_give_up) X(opt_shift)
/* the 25 parameters of Table 1 of the paper */
#define PARAMS(X)                                                                                                                          \
  X(f_et)                                                                                                                                  \
  X(f_mt)                                                                                                                                  \
  X(Y_et) X(Y_tt_re) X(Y_tt_im) X(Y_tm_re) X(Y_tm_im) X(Y_te_re) X(Y_te_im) X(Y_mt_re) X(Y_mt_im) X(tb) X(MHp) X(M33) X(u) X(lam3) X(lam4) \
      X(lam5) X(lam6) X(lam2) X(lam7) X(lam8) X(lam9) X(lam10) X(lamh)
/* output columns; rates are those of the included amplitudes */
#define OUTPUT(X)                                                                                                                         \
  X(m1)                                                                                                                                   \
  X(m2)                                                                                                                                   \
  X(mH) X(mA) X(cba) X(phi) X(mu) X(lam1) X(s12sq) X(s13sq) X(s23sq) X(delta_deg) X(dm21) X(dm3l) X(sum_mnu) X(m_ee) X(m_beta) X(chi2_nu) \
      X(chi2_univ) X(chi2_stu) X(chi2_amu) X(chi2_acc) X(S) X(T) X(U) X(gtau_gmu) X(gtau_ge) X(da_e) X(da_mu) X(d_e) X(d_mu) X(bsg)       \
          X(dmbs) X(btaunu) X(Rgg) X(h_mutau) X(h_etau) X(mu_e_g) X(mu_e_g_HA) X(R_HA) X(tau_e_g) X(tau_mu_g) X(tau_e_g_ximax)            \
              X(tau_e_g_xi0) X(tau_e_g_xim1) X(tau_mu_g_ximax) X(mu_3e) X(mu_3e_dipole) X(mu_3e_contact) X(mu_3e_flip) X(CR_Au) X(CR_Al)  \
                  X(CR_Au_flip) X(tau_3mu) X(tau_e2mu) X(BR1_e) X(BR1_mu) X(BR1_tau) X(BR2_e) X(BR2_mu) X(BR2_tau) X(dy_margin)           \
                      X(dy_untested) X(HB_ratio) X(HB_allowed) X(HS_dchi2) SCALES(X)
/* Scales are given as log10(scale/GeV). lgL_* are the 18 boundary choices, lgLc is their minimum and lgLc_from the
 * number (0-17) of the choice that sets it. lgLc_top and lgLc_2loop use the top-only equations at one and two loops.
 * lgLc_x_m2, _m1, _p1, _p2 are the scales after the matched quartic x is shifted by -2, -1, +1, +2 times its matching
 * correction dl. These last columns are filled only if lgLc is above lgL_checks. vacuum: 1 no deeper minimum found, 0
 * a deeper one exists, -1 not decided. rg_status: 0 all scales are defined, 1 a starting point is already
 * inconsistent, 2 not decided. */
#define SCALES(X)                                                                                                                        \
  X(Q0)                                                                                                                                  \
  X(vacuum)                                                                                                                              \
  X(rg_status) X(lgLc_from) X(lgLc) X(lgL_tree) X(lgL_tree_2Q) X(lgL_tree_ytp) X(lgL_tree_ytm) X(lgL_tree_gsp) X(lgL_tree_gsm) X(lgL_EP) \
      X(lgL_EP_2Q) X(lgL_EP_ytp) X(lgL_EP_ytm) X(lgL_EP_gsp) X(lgL_EP_gsm) X(lgL_PS) X(lgL_PS_2Q) X(lgL_PS_ytp) X(lgL_PS_ytm)            \
          X(lgL_PS_gsp) X(lgL_PS_gsm) X(dl1) X(dl4) X(dl5) X(dl6) X(lgLc_top) X(lgLc_2loop) X(lgLc_l1_m2) X(lgLc_l1_m1) X(lgLc_l1_p1)    \
              X(lgLc_l1_p2) X(lgLc_l4_m2) X(lgLc_l4_m1) X(lgLc_l4_p1) X(lgLc_l4_p2) X(lgLc_l5_m2) X(lgLc_l5_m1) X(lgLc_l5_p1)            \
                  X(lgLc_l5_p2) X(lgLc_l6_m2) X(lgLc_l6_m1) X(lgLc_l6_p1) X(lgLc_l6_p2) X(lgLc_all_m2) X(lgLc_all_m1) X(lgLc_all_p1)     \
                      X(lgLc_all_p2)
/* cuts in the order in which they are tested */
#define CUTS(X)                                                                                                                         \
  X(domain)                                                                                                                             \
  X(hierarchy)                                                                                                                          \
  X(sum_mnu) X(m_beta) X(chi2_acc) X(bsg) X(dmbs) X(btaunu) X(slepton) X(d_e) X(d_mu) X(da_e) X(mu_e_g) X(tau_mu_g) X(tau_e_g) X(mu_3e) \
      X(CR_Au) X(tau_3mu) X(tau_e2mu) X(h_mutau) X(h_etau) X(vacuum) X(boundary) X(scale) X(HB) X(HS)

#define X(n) double n;
typedef struct {
  CONFIG(X)
} Config;
typedef struct {
  PARAMS(X)
} Params;
typedef struct {
  OUTPUT(X)
} Out;
#undef X
#define X(n) CUT_##n,
enum { CUTS(X) NCUTS };
#undef X
extern const char *cut_name[NCUTS];
extern Config cfg;
extern double V, ML[3]; /* v and the charged-lepton masses, set by config_load */

typedef struct {                        /* scalar spectrum and lepton couplings of one point */
  double tb, cb, sba, cba, mh, m[3];    /* m[] = h, H, A */
  double mc[2], c, s, UD[2], US[2], mu; /* charged masses; h_k+ = UD[k] H+ + US[k] h+ */
  double lam1, l3, l4, l5, l6, l7, l8, l10;
  double tri[2][3], g[2][2]; /* couplings of h, H to charged pairs in units of v: basis (HH, hh, Hh) and diagonal mass states */
  cplx F[3][3], Y[3][3], D[3][3], L[3][3][3]; /* F = 2f; D; Lambda^phi */
} Model;

void die(const char *fmt, ...);
/* model.c */
void config_load(const char *path);
int model_build(const Params *p, Model *z); /* 0 if the spectrum is outside the domain */
/* Fills f and Y2 of p so that they give the neutrino mass matrix M (GeV). The scalar inputs and tb of p must be set. */
int reconstruct(const cplx M[3][3], int branch, double y_et, const double *e, Params *p);
/* neutrino.c */
void nufit_load(const char *dir);
double nufit_chi2(int ord, double s12, double s13, double s23, double dm21, double dm3l, double delta_deg);
void nufit_draw(int ord, double (*u)(void), double cut, double *s12, double *s13, double *s23, double *dm21, double *dm3l, double *delta);
void mass_matrix(const Model *z, double unit, cplx M[3][3]);
void neutrino(const Model *z, int ord, Out *o);
/* low_energy.c: everything except LFV */
void lowenergy(const Model *z, Out *o);
void higgs_input(const Model *z, double Rgg, HiggsInput *x);
double h_gammagamma(const Model *z); /* rate over the SM one */
/* lepton_flavour_violation.c */
void lfv_init(void);
void lfv(const Model *z, Out *o);
#define NTERMS 5 /* dipole, photon monopole of neutral and of charged scalars, Z penguin, Higgs penguins */
/* The rate is the returned factor times sum_X |sum_t T[X][t]|^2, where X = L, R is the chirality of the electron. */
double conversion_terms(const Model *z, int gold, cplx T[2][NTERMS]);
/* consistency_scale.c: vacuum search and consistency scales (columns SCALES) */
double heaviest(const Model *z); /* matching scale Q0 */
void scales(const Params *p, const Model *z, Out *o);
void flow(const char *name, const Params *p, const Model *z);
/* constraints.c */
unsigned cuts(const Params *p, const Model *z, int ord, const Out *o, double lfv_factor);
/* main.c: computes all observables of a point and returns the cuts that it fails. With full = 0 it stops before the
 * vacuum search, the scales and HiggsTools. */
unsigned evaluate(const Params *p, const Model *z, int ord, Out *o, int full, double lfv_factor);
void print_row(FILE *f, const Params *p, const Out *o, unsigned fail); /* parameters, output columns, names of the failed cuts */
void scan(long chunk, long n, const char *dir);
/* quadrature.c */
#define NX 241
extern double qx[NX], qy[NX], qw[NX]; /* nodes x, 1-x and weights on (0,1): trapezoidal rule in ln[x/(1-x)] */
void num_init(void);
static inline double lr(double a, double b) {
  double t = (a - b) / b;
  return t == 0 ? 1 / b : (fabs(t) < .5 ? log1p(t) : log(a / b)) / (t * b);
} /* ln(a/b)/(a-b) */
#endif
