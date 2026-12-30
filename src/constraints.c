#include "consistency_scale.h"
#define X(n) #n,
const char *cut_name[NCUTS] = {CUTS(X)};
#undef X
/* Returns one bit per cut, set if the cut fails. A NaN fails every cut. The LFV limits are multiplied by k: the scan
 * uses k > 1 before the optimisation, everything else uses 1. */
unsigned cuts(const Params *p, const Model *z, int ord, const Out *o, double k) {
  unsigned f = 0;
  const double s4 = sqrt(4 * PI);
#define NEED(c, ok)                                                                                                                        \
  if (!(ok)) f |= 1u << CUT_##c
  int in = p->tb >= cfg.tb_min && p->tb <= cfg.tb_max && p->MHp >= 100 && p->MHp <= 2e4 && p->M33 >= 100 && p->M33 <= 2e4 && p->u >= 0 &&
           p->u <= .999 && z->mc[0] >= 100 && z->m[1] >= 100 && z->m[2] >= 100 && z->lam1 <= s4;
  for (const double *y = &p->f_et; y <= &p->Y_mt_im; y++) in &= fabs(*y) <= .1;
  for (const double *l = &p->lam3; l <= &p->lam6; l++) in &= fabs(*l) <= s4;
  for (const double *l = &p->lam2; l <= &p->lamh; l++) in &= fabs(*l) <= 3;
  NEED(domain, in);
  NEED(hierarchy, in_hierarchy(z));
  NEED(chi2_acc, o->chi2_acc <= (ord == NO ? cfg.lim_chi2_NO : cfg.lim_chi2_IO));
  NEED(sum_mnu, o->sum_mnu <= cfg.lim_sum_mnu);
  NEED(m_beta, o->m_beta <= cfg.lim_m_beta);
  NEED(bsg, o->bsg >= cfg.bsg_min && o->bsg <= cfg.bsg_max);
  NEED(dmbs, o->dmbs >= cfg.dmbs_min && o->dmbs <= cfg.dmbs_max);
  NEED(btaunu, o->btaunu >= cfg.btaunu_min && o->btaunu <= cfg.btaunu_max);
  NEED(slepton, o->dy_margin < 1);
  NEED(d_e, fabs(o->d_e) <= cfg.lim_d_e);
  NEED(d_mu, fabs(o->d_mu) <= cfg.lim_d_mu);
  NEED(da_e, fabs(o->da_e) <= cfg.lim_da_e);
  NEED(mu_e_g, o->mu_e_g <= k * cfg.lim_mu_e_g);
  NEED(tau_mu_g, o->tau_mu_g_ximax <= k * cfg.lim_tau_mu_g);
  NEED(tau_e_g, o->tau_e_g_ximax <= k * cfg.lim_tau_e_g);
  NEED(mu_3e, o->mu_3e <= k * cfg.lim_mu_3e);
  NEED(CR_Au, o->CR_Au <= k * cfg.lim_CR_Au);
  NEED(tau_3mu, o->tau_3mu <= k * cfg.lim_tau_3mu);
  NEED(tau_e2mu, o->tau_e2mu <= k * cfg.lim_tau_e2mu);
  NEED(h_mutau, o->h_mutau <= cfg.lim_h_mutau);
  NEED(h_etau, o->h_etau <= cfg.lim_h_etau);
  NEED(vacuum, o->vacuum == 1);
  NEED(boundary, o->rg_status == 0);
  NEED(scale, o->lgLc >= cfg.lgL_checks);
  NEED(HB, o->HB_allowed == 1);
  NEED(HS, o->HS_dchi2 <= cfg.lim_HS);
#undef NEED
  return f;
}
