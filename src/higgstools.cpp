/* HiggsBounds and HiggsSignals through HiggsTools. H and A are produced through their effective couplings, the
 * charged scalars in pp -> t b h+ and t -> b h+. */
#include "higgstools.h"
#include <cstdio>
#include <cstdlib>
#ifdef HIGGSTOOLS
#include "Higgs/Bounds.hpp"
#include "Higgs/Predictions.hpp"
#include "Higgs/Signals.hpp"
#include <memory>
#include <unistd.h>
namespace HP = Higgs::predictions;
using cd = std::complex<double>;
static std::unique_ptr<Higgs::Bounds> HB;
static std::unique_ptr<Higgs::Signals> HS;
static double sm;

void higgs_load(const char *hb, const char *hs, double m_h) {
  std::fflush(stdout);
  int out = dup(1);
  dup2(2, 1); /* HiggsTools prints its one-time warnings to stdout, where the table goes */
  HB = std::make_unique<Higgs::Bounds>(hb);
  HS = std::make_unique<Higgs::Signals>(hs);
  Higgs::Predictions p;
  auto &h = p.addParticle(HP::BsmParticle{"h", HP::ECharge::neutral, HP::CP::even});
  h.setMass(m_h);
  HP::effectiveCouplingInput(h, HP::smLikeEffCouplings, HP::ReferenceModel::SMHiggsEW);
  sm = (*HS)(p);
  (*HB)(p);
  std::fflush(stdout);
  dup2(out, 1);
  close(out);
}
void higgs_run(const HiggsInput *x, double *ratio, double *allowed, double *chi2) {
  static const char *N[3] = {"h", "H", "A"}, *C[2] = {"Hp1", "Hp2"};
  Higgs::Predictions p;
  for (int i = 0; i < 3; i++) {
    p.addParticle(HP::BsmParticle{N[i], HP::ECharge::neutral, i < 2 ? HP::CP::even : HP::CP::odd}).setMass(x->m[i]);
  }
  for (int i = 0; i < 2; i++) p.addParticle(HP::BsmParticle{C[i], HP::ECharge::single, HP::CP::undefined}).setMass(x->mc[i]);
  for (int i = 0; i < 3; i++) {
    HP::NeutralEffectiveCouplings k;
    auto &X = p.particle(N[i]);
    cd up = i < 2 ? cd(x->kq[i]) : cd(0, x->tb);
    k.tt = k.cc = up;
    k.bb = k.ss = std::conj(up);
    k.mumu = cd(x->kl[i][0][0], x->kl[i][0][1]);
    k.tautau = cd(x->kl[i][1][0], x->kl[i][1][1]);
    if (i < 2) k.ZZ = k.WW = x->kV[i];
    if (i == 0) {
      k.gg = x->kq[0];
      k.gamgam = x->kgam;
      k.Zgam = x->kV[0];
    }
    /* last argument: for h use our photon rate, which contains the charged scalars; the default recomputes it from the t and W couplings
     * and ignores k.gamgam */
    HP::effectiveCouplingInput(X, k, i ? HP::ReferenceModel::SMHiggs : HP::ReferenceModel::SMHiggsEW, true, i > 0);
    X.setDecayWidth(HP::Decay::emu, x->lfv[i][0]);
    X.setDecayWidth(HP::Decay::etau, x->lfv[i][1]);
    X.setDecayWidth(HP::Decay::mutau, x->lfv[i][2]);
  }
  auto &H = p.particle("H"), &A = p.particle("A");
  A.setDecayWidth(HP::ChainDecay::Z, "h", x->AZh);
  A.setDecayWidth(HP::ChainDecay::Z, "H", x->AZH);
  H.setDecayWidth(HP::ChainDecay::Z, "A", x->HZA);
  static const HP::Decay L[3] = {HP::Decay::enu, HP::Decay::munu, HP::Decay::taunu},
                         Q[6] = {HP::Decay::cs, HP::Decay::cb, HP::Decay::us, HP::Decay::ud, HP::Decay::ub, HP::Decay::cd};
  for (int c = 0; c < 2; c++) {
    auto &X = p.particle(C[c]);
    for (int j = 0; j < 3; j++) X.setDecayWidth(L[j], x->lnu[c][j]);
    X.setDecayWidth(HP::Decay::tb, x->tb_w[c]);
    for (int j = 0; j < 6; j++) X.setDecayWidth(Q[j], x->qq[c][j]);
    for (int j = 0; j < 3; j++) X.setDecayWidth(HP::ChainDecay::W, N[j], x->toW[c][j]);
    if (c) {
      X.setDecayWidth(HP::ChainDecay::Z, "Hp1", x->h2Zh1);
      for (int j = 0; j < 2; j++)
        if (x->h2h1[j] > 0) X.setDecayWidth("Hp1", N[j], x->h2h1[j]);
    }
    X.setCxn(HP::Collider::LHC13, HP::Production::Hpmtb,
             HP::EffectiveCouplingCxns::ppHpmtb(HP::Collider::LHC13, x->mc[c], x->ytb[c], x->ytb[c], x->brt[c]));
    if (x->brt[c] > 0) X.setCxn(HP::Collider::LHC13, HP::Production::brtHpb, x->brt[c]);
    H.setDecayWidth(HP::ChainDecay::W, C[c], x->toWhk[1][c]);
    A.setDecayWidth(HP::ChainDecay::W, C[c], x->toWhk[2][c]);
  }
  if (x->Hhh > 0) H.setDecayWidth("h", "h", x->Hhh);
  if (x->HAA > 0) H.setDecayWidth("A", "A", x->HAA);
  for (int j = 0; j < 3; j++)
    if (x->Hcc[j] > 0) H.setDecayWidth(C[j / 2], C[(j + 1) / 2], x->Hcc[j]);
  auto r = (*HB)(p);
  *allowed = r.allowed;
  *ratio = 0;
  for (auto &l : r.selectedLimits) *ratio = std::max(*ratio, l.second.obsRatio());
  *chi2 = (*HS)(p)-sm;
}
#else
void higgs_load(const char *, const char *, double) {
  std::fputs("zee: built without HiggsTools, see README\n", stderr);
  std::exit(1);
}
void higgs_run(const HiggsInput *, double *, double *, double *) {}
#endif
