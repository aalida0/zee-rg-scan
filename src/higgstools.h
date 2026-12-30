/* Input of HiggsTools: plain numbers, filled by higgs_input() in low_energy.c and read by higgstools.cpp. Widths are in
 * GeV. Index 0 1 2 is h H A for neutral and 0 1 is h1+ h2+ for charged scalars. */
#ifndef HIGGSTOOLS_H
#define HIGGSTOOLS_H
typedef struct {
  double m[3], mc[2], kq[2], kV[2], tb, kgam; /* quark and gauge couplings of h, H over the SM ones; A couples with +-i tb */
  double kl[3][2][2];                         /* mu, tau couplings over the SM ones, real and imaginary part */
  double lfv[3][3];                           /* e mu, e tau, mu tau */
  double AZh, AZH, HZA, toWhk[3][2];          /* gauge channels, phi -> W-+ h_k+- summed over charges */
  double Hhh, HAA, Hcc[3];                    /* H -> hh, AA, h1h1, h1h2, h2h2 */
  double lnu[2][3], tb_w[2], qq[2][6], toW[2][3], h2Zh1,
      h2h1[2];           /* charged states: l nu, t b, (cs cb us ud ub cd), W phi, Z h1+, h1+ h/H */
  double ytb[2], brt[2]; /* coupling to t b, BR(t -> h+ b) */
} HiggsInput;
#ifdef __cplusplus
extern "C" {
#endif
void higgs_load(const char *hb, const char *hs, double m_h); /* data sets of HiggsBounds and HiggsSignals */
void higgs_run(const HiggsInput *x, double *hb_ratio, double *hb_allowed,
               double *hs_chi2); /* hs_chi2 relative to a SM Higgs boson of the same mass */
#ifdef __cplusplus
}
#endif
#endif
