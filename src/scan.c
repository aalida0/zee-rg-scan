#include "consistency_scale.h"
/* The scan. For each parameter set: draw it, solve for the Yukawa couplings (two roots), apply the fast cuts,
 * optimise the seven free quartics, then compute everything else. */
static unsigned long long rng;
static double rnd(void) {
  unsigned long long w = (rng += 0x9e3779b97f4a7c15ull);
  w = (w ^ w >> 30) * 0xbf58476d1ce4e5b9ull;
  w = (w ^ w >> 27) * 0x94d049bb133111ebull;
  return ((w ^ w >> 31) >> 11) * 0x1p-53;
} /* splitmix64 */
static double lin(double a, double b) { return a + (b - a) * rnd(); }
static double lg(double a, double b) { return a * pow(b / a, rnd()); }
static double slg(double a, double b) {
  double x = lg(a, b);
  return rnd() < .5 ? -x : x;
}

/* Neutrino mass matrix in GeV. The oscillation parameters are drawn from the NuFIT likelihood, the Majorana phases
 * are flat. */
static void draw_neutrino(int o, cplx M[3][3]) {
  double s12, s13, s23, d21, d3, del;
  nufit_draw(o, rnd, cfg.draw_chi2, &s12, &s13, &s23, &d21, &d3, &del);
  d3 = fabs(d3);
  double hi = o == NO ? cfg.ml_max_NO : cfg.ml_max_IO, ml = rnd() < .5 ? lin(0, hi) : lg(1e-5, hi),
         m[3] = {ml, sqrt(ml * ml + d21), sqrt(ml * ml + d3)};
  if (o == IO) {
    m[2] = ml;
    m[1] = sqrt(ml * ml + d3);
    m[0] = sqrt(m[1] * m[1] - d21);
  }
  double S1 = sqrt(s12), C1 = sqrt(1 - s12), S2 = sqrt(s23), C2 = sqrt(1 - s23), S3 = sqrt(s13), C3 = sqrt(1 - s13);
  cplx e = cexp(I * del * PI / 180), ph[3] = {1, cexp(I * lin(0, 2 * PI)), cexp(I * lin(0, 2 * PI))};
  cplx U[3][3] = {{C1 * C3, S1 * C3, S3 / e},
                  {-S1 * C2 - C1 * S2 * S3 * e, C1 * C2 - S1 * S2 * S3 * e, S2 * C3},
                  {S1 * S2 - C1 * C2 * S3 * e, -C1 * S2 - S1 * C2 * S3 * e, C2 * C3}};
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      M[i][j] = 0;
      for (int k = 0; k < 3; k++) M[i][j] += conj(U[i][k] * U[j][k]) * m[k] * ph[k] * 1e-9;
    }
}
/* Draws the spectrum through the quartics that set the mass splittings. The other quartics get neutral starting
 * values; the optimiser sets them. */
static void draw_scalars(Params *p) {
  memset(p, 0, sizeof *p);
  p->tb = lg(cfg.tb_min, cfg.tb_max);
  p->MHp = lg(100, cfg.m_max);
  p->M33 = p->MHp * lg(1. / 3, 3);
  p->u = lin(0, 1) * .999;
  p->lam4 = lin(-cfg.lam4_max, cfg.lam4_max);
  p->lam5 = slg(1e-5, cfg.lam5_max);
  p->lam6 = slg(1e-6, cfg.lam6_max);
  p->lam3 = .4;
  p->lam2 = .25;
  p->lam8 = .25;
  p->lam9 = .15;
  p->lamh = .2;
}

/* The optimiser: differential evolution (best/1/bin) in l3, l2, l7, l8, l9, l10, lh at fixed spectrum. It maximises
 * the smallest scale over the 18 boundary choices, with the top-only equations. A trial is dropped as soon as one
 * choice is worse than the member that it competes with. If opt_shift > 0, the scales with l1, l4, l5 or l6 shifted
 * by opt_shift matching corrections count too, which keeps the result away from the edge of stability. */
enum { D_ = 7, NPOP = 42 };
static const double lo[D_] = {-.5, 0, -2, -2, -2, -2, 0}, hi[D_] = {1.5, 2, 2, 2, 2, 2, 2};
static void set(Params *p, const double *x) {
  p->lam3 = x[0];
  p->lam2 = x[1];
  p->lam7 = x[2];
  p->lam8 = x[3];
  p->lam9 = x[4];
  p->lam10 = x[5];
  p->lamh = x[6];
}
/* Tests of a trial, with the ones that fail most often first: boundary choice (6*scheme + input), shifted quartic (0
 * none; 1, 2, 3, 4 for l1, l4, l5, l6) and the sign of the shift. */
static const struct {
  signed char k, x, s;
} T_[] = {{5, 1, -1}, {5, 4, 1}, {5, 4, -1}, {5, 1, 1},   {5, 3, -1},  {5, 3, 1},   {5, 2, -1}, {5, 2, 1},  {3, 1, -1},
          {2, 1, -1}, {3, 4, 1}, {2, 4, 1},  {11, 1, -1}, {17, 1, -1}, {14, 1, -1}, {8, 1, -1}, {11, 4, 1}, {17, 4, 1},
          {5, 0, 0},  {3, 0, 0}, {2, 0, 0},  {0, 0, 0},   {4, 0, 0},   {8, 0, 0},   {11, 0, 0}, {17, 0, 0}, {14, 0, 0},
          {15, 0, 0}, {9, 0, 0}, {6, 0, 0},  {12, 0, 0},  {16, 0, 0},  {10, 0, 0},  {1, 0, 0},  {7, 0, 0},  {13, 0, 0}};
enum { NT_ = sizeof T_ / sizeof *T_, NEARLY = 2 }; /* the first NEARLY tests rank the first generations */
static double reach(const Params *p, const Model *z, int n,
                    double beat) { /* smallest scale; stops at the first one <= beat; negative values rank points that fail at the start */
  double q[NQ], L = INFINITY, v, d[NMATCH];
  quartics(p, z, q);
  if (!(q[LH] > 0)) return -10;
  if ((v = min_vred(q)) <= 1e-6) return -1 + fmax(v, -5);
  if (violation(q)) return -.5;
  shift_size(p, z, 1e-4, d);
  for (int i = 0; i < n && L > beat; i++) {
    double s[NMATCH] = {0};
    if (T_[i].x) {
      if (cfg.opt_shift == 0 && i) continue;
      s[T_[i].x - 1] = T_[i].s * cfg.opt_shift * d[T_[i].x - 1];
    }
    L = fmin(L, scale_top(p, z, T_[i].k, s, 1e-4));
  }
  return L;
}
static double optimise(Params *p) { /* returns log10 of the scale; p gets the best quartics */
  static double x[NPOP][D_], f[NPOP];
  Model z;
  int b = 0, n = NEARLY;
  for (int i = 0; i < NPOP; i++) {
    for (int j = 0; j < D_; j++) x[i][j] = i ? lin(lo[j], hi[j]) : 0;
    if (!i) {
      double s[D_] = {p->lam3, p->lam2, p->lam7, p->lam8, p->lam9, p->lam10, p->lamh};
      memcpy(x[0], s, sizeof s);
    }
    set(p, x[i]);
    model_build(p, &z);
    double r = h_gammagamma(&z);
    f[i] = r < cfg.Rgg_min || r > cfg.Rgg_max ? -20 : reach(p, &z, n, -99);
    if (f[i] > f[b]) b = i;
  }
  for (int g = 0; g < cfg.opt_generations; g++) {
    if (g == cfg.opt_test) {
      if (f[b] < cfg.opt_give_up) break;
      n = NT_;
      b = 0;
      for (int i = 0; i < NPOP; i++) {
        if (f[i] > 0) {
          set(p, x[i]);
          model_build(p, &z);
          f[i] = reach(p, &z, n, -99);
          if (f[i] > 0 && vacuum(p, &z) != 1) f[i] = -15;
        }
        if (f[i] > f[b]) b = i;
      }
    }
    double F = lin(.5, 1);
    for (int i = 0; i < NPOP; i++) {
      int r1, r2, jr = D_ * rnd();
      do r1 = NPOP * rnd();
      while (r1 == i);
      do r2 = NPOP * rnd();
      while (r2 == i || r2 == r1);
      double t[D_], y;
      for (int j = 0; j < D_; j++) {
        t[j] = j == jr || rnd() < .7 ? x[b][j] + F * (x[r1][j] - x[r2][j]) : x[i][j];
        if (t[j] < lo[j] || t[j] > hi[j]) t[j] = lin(lo[j], hi[j]);
      }
      set(p, t);
      model_build(p, &z);
      double r = h_gammagamma(&z);
      if (r < cfg.Rgg_min || r > cfg.Rgg_max) continue;
      y = reach(p, &z, n, f[i]);
      if (y <= f[i] || y > f[b] && vacuum(p, &z) != 1) continue; /* every new best point has a stable vacuum */
      memcpy(x[i], t, sizeof t);
      f[i] = y;
      if (y > f[b]) b = i;
    }
  }
  set(p, x[b]);
  return f[b];
}

static void row_head(FILE *f) {
#define X(n) fputs("," #n, f);
  fputs("name,ordering,set,root", f);
  PARAMS(X)
  OUTPUT(X)
#undef X
      fputs(",fail\n", f);
}
/* Runs chunk k with n parameter sets per ordering. Writes chunk_<k>.csv with every optimised point above lgL_checks,
 * and chunk_<k>.txt with the settings, the code version and the counts. The result is the same on every machine. */
void scan(long k, long n, const char *dir) {
  enum { DRAWN, NOMODEL, CHEAP, OPT, GAVEUP, FULL, PASS, NC };
  static const char *cn[NC] = {"roots_reconstructed",
                               "no_valid_spectrum_or_reconstruction",
                               "pass_cheap_cuts",
                               "optimised",
                               "unstable_at_the_boundary",
                               "scale_above_lgL_checks",
                               "pass_all_cuts"};
  long cnt[2][NC] = {{0}}, first[2][NCUTS] = {{0}}, any[2][NCUTS] = {{0}}, last[2][NCUTS] = {{0}}, live[2][SHIFTS + 3] = {{0}};
  char path[4096], tmp[4200];
  rng = 0x5ca1ab1eull + 0x632be59bd9b4e019ull * (unsigned long long)(k + 1);
  for (int i = 0; i < 8; i++) rnd();
  snprintf(path, sizeof path, "%s/chunk_%06ld.csv", dir, k);
  snprintf(tmp, sizeof tmp, "%s.part", path);
  FILE *f = fopen(tmp, "w");
  if (!f) die("cannot write %s", tmp);
  row_head(f);
  for (long i = 0; i < 2 * n; i++) {
    int o = i & 1;
    cplx M[3][3];
    Params s;
    draw_neutrino(o, M);
    draw_scalars(&s);
    double yet = slg(1e-7, cfg.Y_et_max);
    unsigned long long keep = rng; /* each set continues from its own state: the optimiser does not change the sequence of parameter sets */
    for (int root = 0; root < 2; root++) {
      Params p = s;
      Model z;
      Out r;
      rng = keep ^ (0xd1b54a32d192ed03ull * (root + 1));
      cnt[o][DRAWN]++;
      if (!reconstruct(M, root, yet, NULL, &p) || !model_build(&p, &z)) {
        cnt[o][NOMODEL]++;
        continue;
      }
      unsigned bad = evaluate(&p, &z, o, &r, 0, cfg.scan_lfv);
      for (int c = 0; c < NCUTS; c++)
        if (bad >> c & 1) any[o][c]++;
      if (bad) {
        first[o][__builtin_ctz(bad)]++;
        continue;
      }
      cnt[o][CHEAP]++;
      double L = optimise(&p);
      cnt[o][OPT]++;
      if (L <= 0) {
        cnt[o][GAVEUP]++;
        continue;
      }
      model_build(&p, &z);
      bad = evaluate(&p, &z, o, &r, 1, 1);
      if (!(r.lgLc >= cfg.lgL_checks)) continue; /* below: not written */
      cnt[o][FULL]++;
      for (int c = 0; c < NCUTS; c++)
        if (bad >> c & 1) last[o][c]++;
      cnt[o][PASS] += !bad;
      if (!bad) { /* accepted points that stay above lgL_checks: each shift; every single +-1; every single +-1 and +-2; the same with all
                     shifted together */
        const double *L = &r.lgLc_l1_m2;
        int one = 1, two = 1, all = 1;
        for (int i = 0; i < SHIFTS; i++) {
          int ok = L[i] >= cfg.lgL_checks, t = i % 4 == 0 || i % 4 == 3;
          live[o][i] += ok;
          all &= ok;
          if (i < 4 * NMATCH) {
            two &= ok;
            if (!t) one &= ok;
          }
        }
        live[o][SHIFTS] += one;
        live[o][SHIFTS + 1] += two;
        live[o][SHIFTS + 2] += all;
      }
      fprintf(f, "%ld-%ld-%d,%s,%ld-%ld,%d", k, i, root, o == NO ? "NO" : "IO", k, i, root);
      print_row(f, &p, &r, bad);
    }
    rng = keep;
  }
  if (ferror(f) || fclose(f) || rename(tmp, path)) die("cannot write %s", path);
  snprintf(path, sizeof path, "%s/chunk_%06ld.txt", dir, k);
  f = fopen(path, "w");
  if (!f) die("cannot write %s", path);
  fprintf(f, "version %s\nchunk %ld\nparameter_sets_per_ordering %ld\n\n# settings\n", VERSION, k, n);
#define X(n) fprintf(f, #n " = %.17g\n", cfg.n);
  CONFIG(X)
#undef X
  fprintf(f, "\n# counts of parameter points                 NO         IO\n");
  for (int c = 0; c < NC; c++) fprintf(f, "%-38s %10ld %10ld\n", cn[c], cnt[0][c], cnt[1][c]);
  fprintf(f, "\n# rejected by each cut: before the optimiser (first cut that fails; all that fail), after it (all that fail)\n");
  for (int c = 0; c < NCUTS; c++)
    fprintf(f, "%-12s NO %8ld %8ld %6ld   IO %8ld %8ld %6ld\n", cut_name[c], first[0][c], any[0][c], last[0][c], first[1][c], any[1][c],
            last[1][c]);
  static const char *q[NMATCH + 1] = {"l1", "l4", "l5", "l6", "all"}, *st[4] = {"-2", "-1", "+1", "+2"},
                                *sum[3] = {"every_single_1", "every_single_1_2", "every_shift"};
  fprintf(f, "\n# accepted points with shifted matched quartics: scale stays above 10^%g GeV / does not\n", cfg.lgL_checks);
  for (int i = 0; i < SHIFTS + 3; i++) {
    char nm[32];
    if (i < SHIFTS)
      sprintf(nm, "%s%s", q[i / 4], st[i % 4]);
    else
      strcpy(nm, sum[i - SHIFTS]);
    fprintf(f, "%-18s NO %6ld %6ld   IO %6ld %6ld\n", nm, live[0][i], cnt[0][PASS] - live[0][i], live[1][i], cnt[1][PASS] - live[1][i]);
  }
  if (fclose(f)) die("cannot write %s", path);
}
