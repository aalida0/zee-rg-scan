/* Running of the couplings. The quartics are stored in q[NQ] in the order l1 l2 l3 l4 Re(l5 l6 l7) l8 l9 Re l10 lh,
 * followed by the imaginary parts of l5 l6 l7 l10. */
#ifndef CONSISTENCY_SCALE_H
#define CONSISTENCY_SCALE_H
#include "zee.h"
enum { L1, L2, L3, L4, L5, L6, L7, L8, L9, L10, LH, I5, I6, I7, I10, NQ };
/* The complete state has NZ numbers: g1 g2 g3 | yt rt yb rb | Y1 | Y2 | f12 f13 f23 | q, with q starting at ZQ.
 * The top-only state is g1 g2 g3 yt rt | q, with q starting at ZT. */
enum { NG = 3, NZ = 68, ZQ = 53, ZT = 5 };
enum { OK_, UNITARITY, BFB, PERTURBATIVITY, YUKAWA, MARGINAL, NOSCALE }; /* what ends the evolution; MARGINAL and NOSCALE carry no scale */
typedef void Rhs(const double *z, double *d);
void rhs_full(const double *z, double *d);
void rhs_top(const double *z, double *d);
void rhs_top2(const double *z, double *d); /* one plus two loops, two_loop_beta.c */
/* Minimum of the reduced quartic potential, never too high and at most 1e-9 too low for real quartics. For complex
 * quartics it is a lower bound. Beyond +-1e-3 only the sign is meaningful, because the search stops there. */
double min_vred(const double *q);
int unitary(const double *q, double x); /* 1 if all |eigenvalues| of the two-particle matrix are below x */
int violation(const double *q);         /* OK_ or the condition that fails */
/* Runs from ln Q = t0 to t1 and returns log10 of the scale where the first condition fails, or of the end. */
double evolve(Rhs *rhs, int n, const double *z0, double t0, double t1, double rtol, int *why);
#define RTOL 1e-6 /* relative step error of the evolution; scales are then stable to about 1e-4 in log10 */
#define VARIANTS 18
#define NMATCH 4  /* quartics changed by the matching: l1 l4 l5 l6 */
#define SHIFTS 20 /* these one by one and all together, each by -2 -1 +1 +2 */
int in_hierarchy(const Model *z); /* domain of the one-loop matching: mass ratio and trilinear coupling */
/* Scale of one boundary choice with the top-only equations, after adding shift[] to l1, l4, l5, l6. rtol also sets
 * the accuracy of the matching. */
double scale_top(const Params *p, const Model *z, int variant, const double shift[NMATCH], double rtol);
/* Size of the matching corrections of l1, l4, l5, l6 with the effective potential at 2 Q0. The optimiser uses these
 * for all boundary choices to save time. */
void shift_size(const Params *p, const Model *z, double rtol, double d[NMATCH]);
typedef struct {
  double L[VARIANTS], Lc, Lshift[SHIFTS], Lc1, Lc2, Q0, ds[VARIANTS][NMATCH], start[VARIANTS][ZT + NQ], t0[VARIANTS];
  int why[VARIANTS], lim, status, in_domain;
} Scale; /* scales in log10(GeV) */
void quartics(const Params *p, const Model *z, double *q);
void consistency(const Params *p, const Model *z, Scale *s); /* the 18 boundary choices */
void checks(Scale *s);                                       /* the shifts and the two-loop run, from the boundaries of consistency() */
/* matching.c: one-loop matching of l1, l4, l5, l6 at Q, with the effective potential (ps = 0) or the pole-symmetric
 * prescription (ps = 1). Returns 0 if it does not converge. */
int match(const Model *z, const Params *p, const double *q0, double Q, const double g[4], int ps, double tol, double *q);
/* vacuum.c: 1 if no minimum deeper than the electroweak one is found, 0 if one is found, -1 unresolved */
int vacuum(const Params *p, const Model *z);
#endif
