#include "consistency_scale.h"
/* zee scan <config> <chunk> <n> <dir> -> one table and one settings file per chunk (scan.c)
 * zee flow <config> <points.csv>      -> the running of the quartics for the 18 boundary choices, also with shifted l1
 * zee refit <config> <points.csv>     -> the points refitted with random corrections to the terms of the neutrino mass matrix
 * zee amp <config> <points.csv>       -> the terms of the mu-e conversion amplitude in aluminium
 * zee eval <config> <points.csv>      -> CSV on stdout
 * points.csv has a header with name, ordering (NO/IO) and the 25 parameters of Table 1 */
static int higgs_on;
unsigned evaluate(const Params *p, const Model *z, int ord, Out *r, int full, double k) {
  for (double *x = (double *)r; x < (double *)(r + 1); x++) *x = NAN;
  r->m1 = z->mc[0];
  r->m2 = z->mc[1];
  r->mH = z->m[1];
  r->mA = z->m[2];
  r->cba = z->cba;
  r->phi = atan2(z->s, z->c);
  r->mu = z->mu;
  r->lam1 = z->lam1;
  neutrino(z, ord, r);
  lowenergy(z, r);
  lfv(z, r);
  r->chi2_acc = r->chi2_nu + r->chi2_univ + r->chi2_stu + r->chi2_amu;
  const unsigned late = ~((1u << CUT_vacuum) - 1); /* vacuum and later cuts */
  if (!full) return cuts(p, z, ord, r, k) & ~late;
  scales(p, z, r);
  if (r->lgLc >= cfg.lgL_checks && higgs_on) {
    HiggsInput x;
    higgs_input(z, r->Rgg, &x);
    higgs_run(&x, &r->HB_ratio, &r->HB_allowed, &r->HS_dchi2);
  }
  return cuts(p, z, ord, r, k);
}
void print_row(FILE *f, const Params *p, const Out *r, unsigned bad) {
  if (p)
    for (const double *x = (const double *)p; x < (const double *)(p + 1); x++) fprintf(f, ",%.17g", *x);
  for (const double *x = (const double *)r; x < (const double *)(r + 1); x++) fprintf(f, ",%.12g", *x);
  putc(',', f);
  for (int k = 0, c = 0; k < NCUTS; k++)
    if (bad >> k & 1) fprintf(f, "%s%s", c++ ? ";" : "", cut_name[k]);
  putc('\n', f);
}
static double rnd1(unsigned long long *s) { /* splitmix64 in (-1, 1) */
  unsigned long long w = (*s += 0x9e3779b97f4a7c15ull);
  w = (w ^ w >> 30) * 0xbf58476d1ce4e5b9ull;
  w = (w ^ w >> 27) * 0x94d049bb133111ebull;
  return ((w ^ w >> 31) >> 11) * 0x1p-52 - 1;
}
/* Neutrino refit (Sec. 6.2). Every term of X is multiplied by 1 + e with random e, once for each size, and the Yukawa
 * couplings are solved again for the same neutrino mass matrix, scalar sector and Y_et. The neutrino observables
 * cannot change. Everything else is computed again and all cuts are applied. The seed is a hash (FNV-1a) of the name,
 * so the result does not depend on the order of the points. */
static void refit(const char *id, int o, const Params *p, const Model *z) {
  static const double size[4] = {0, .01, .05, .1};
  cplx M[3][3];
  Out r0, r;
  unsigned long long seed = 0xcbf29ce484222325ull;
  for (const char *c = id; *c; c++) seed = (seed ^ (unsigned char)*c) * 0x100000001b3ull;
  mass_matrix(z, 1, M);
  evaluate(p, z, o, &r0, 0, 1);
  for (int k = 0; k < 4; k++) {
    double e[7], best = INFINITY;
    Params u = *p, t;
    Model y;
    for (int i = 0; i < 7; i++) e[i] = size[k] * rnd1(&seed);
    for (int root = 0; root < 2; root++) {
      t = *p;
      if (!reconstruct(M, root, p->Y_et, e, &t)) continue;
      double d = fabs(log(t.f_et / t.f_mt * p->f_mt / p->f_et));
      if (d < best) {
        best = d;
        u = t;
      }
    }
    if (!(best < INFINITY) || !model_build(&u, &y)) die("%s: refit failed", id);
    evaluate(&u, &y, o, &r, 1, 1);
    r.chi2_acc += r0.chi2_nu - r.chi2_nu;
    r.sum_mnu = r0.sum_mnu;
    r.m_beta = r0.m_beta;
    unsigned bad = cuts(&u, &y, o, &r, 1);
    printf("%s,%s,%g,%.7g,%.7g,%.7g,%.7g,%.9g,", id, o == NO ? "NO" : "IO", size[k], r.mu_e_g, r.CR_Al, r.tau_e_g, r.chi2_acc, r.lgLc);
    for (int c = 0, n = 0; c < NCUTS; c++)
      if (bad >> c & 1) printf("%s%s", n++ ? ";" : "", cut_name[c]);
    putchar('\n');
  }
}
static void amp(const char *id, const Model *z) {
  cplx T[2][NTERMS];
  double n = conversion_terms(z, 0, T);
  for (int X = 0; X < 2; X++) {
    cplx s = 0;
    printf("%s,%c", id, X ? 'R' : 'L');
    for (int t = 0; t < NTERMS; t++) {
      s += T[X][t];
      printf(",%.5g,%.5g", creal(T[X][t]), cimag(T[X][t]));
    }
    printf(",%.6g\n", n * creal(s * conj(s)));
  }
}
enum { EVAL, FLOW, REFIT, AMP };
static void eval(const char *path, int run) {
#define X(n) #n,
  static const char *par[] = {PARAMS(X)}, *out[] = {OUTPUT(X)};
#undef X
  enum { NP = sizeof par / sizeof *par, NO_ = sizeof out / sizeof *out };
  FILE *f = strcmp(path, "-") ? fopen(path, "r") : stdin;
  char line[8192], *rest, *t;
  int col[256], n = 0, name = -1, ord = -1;
  if (!f || !fgets(line, sizeof line, f)) die("cannot read %s", path);
  line[strcspn(line, "\r\n")] = 0;
  for (rest = line; (t = strsep(&rest, ",")); n++) { /* strsep keeps empty fields, such as fail of an accepted point */
    if (n == 256) die("too many columns");
    col[n] = -1;
    for (int k = 0; k < NP; k++)
      if (!strcmp(t, par[k])) col[n] = k;
    if (!strcmp(t, "name")) name = n;
    if (!strcmp(t, "ordering")) ord = n;
  }
  unsigned have = 0;
  for (int i = 0; i < n; i++)
    if (col[i] >= 0) have |= 1u << col[i];
  if (name < 0 || ord < 0 || have != (1u << NP) - 1) die("%s needs the columns name, ordering and the 25 parameters", path);
  if (run == FLOW)
    puts("name,choice,shift,lgQ,l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,lh,unitarity,vred");
  else if (run == REFIT)
    puts("name,ordering,size,mu_e_g,CR_Al,tau_e_g,chi2_acc,lgLc,fail");
  else if (run == AMP)
    puts(
        "name,electron,dipole_re,dipole_im,photon_neutral_re,photon_neutral_im,photon_charged_re,photon_charged_im,Z_re,Z_im,higgs_re,"
        "higgs_im,"
        "rate");
  else {
    printf("name,ordering");
    for (int k = 0; k < NO_; k++) printf(",%s", out[k]);
    puts(",fail");
  }
  while (fgets(line, sizeof line, f)) {
    double v[NP];
    int i = 0, o = NO;
    const char *id = "";
    char *e;
    line[strcspn(line, "\r\n")] = 0;
    if (!*line) continue;
    for (rest = line; (t = strsep(&rest, ",")); i++) {
      if (i >= n) die("row with too many columns");
      if (i == name)
        id = t;
      else if (i == ord) {
        if (strcmp(t, "NO") && strcmp(t, "IO")) die("ordering '%s'", t);
        o = t[0] == 'N' ? NO : IO;
      } else if (col[i] >= 0) {
        v[col[i]] = strtod(t, &e);
        if (e == t || *e) die("%s: bad number '%s'", id, t);
      }
    }
    if (i != n) die("%s: row with %d of %d columns", id, i, n);
    Params p;
    memcpy(&p, v, sizeof p);
    Model z;
    Out r;
    for (int k = 0; k < NO_; k++) ((double *)&r)[k] = NAN;
    if (run) {
      if (!model_build(&p, &z)) continue;
      if (run == FLOW) flow(id, &p, &z);
      if (run == REFIT) refit(id, o, &p, &z);
      if (run == AMP) amp(id, &z);
      continue;
    }
    unsigned bad = model_build(&p, &z) ? evaluate(&p, &z, o, &r, 1, 1) : 1;
    printf("%s,%s", id, o == NO ? "NO" : "IO");
    print_row(stdout, NULL, &r, bad);
  }
}
int main(int argc, char **argv) {
  static const char *mode[4] = {"eval", "flow", "refit", "amp"};
  int sc = argc == 6 && !strcmp(argv[1], "scan"), run = 0;
  while (!sc && run < 4 && strcmp(argc == 4 ? argv[1] : "", mode[run])) run++;
  if (run == 4) die("usage: zee eval|flow|refit|amp <config> <points.csv> | zee scan <config> <chunk> <sets per ordering> <directory>");
  const char *nufit = getenv("ZEE_NUFIT"), *hb = getenv("ZEE_HBDATASET"), *hs = getenv("ZEE_HSDATASET");
  config_load(argv[2]);
  num_init();
  nufit_load(nufit ? nufit : "nufit"); /* folder with the NuFIT tables */
  lfv_init();
  if (hb && hs) {
    higgs_load(hb, hs, cfg.m_h);
    higgs_on = 1;
  } else if (sc)
    die("scan needs ZEE_HBDATASET and ZEE_HSDATASET");
  if (!sc) {
    eval(argv[3], run);
    return ferror(stdout) || fclose(stdout);
  }
  char *e, *g;
  long k = strtol(argv[3], &e, 10), n = strtol(argv[4], &g, 10);
  if (*e || *g || k < 0 || n < 1) die("bad chunk or number of sets");
  scan(k, n, argv[5]);
  return 0;
}
