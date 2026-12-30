"""Table of the paper with the effect of corrections to the neutrino mass matrix.

    python3 analysis/neutrino_refit_table.py <table of the reported points> <output of ./zee refit>

A refitted point is allowed if it passes every cut and has chi2_acc within 10 of the smallest value of its ordering
in the table, as the reported points. For several draws, repeat the points with the names <name>#1, <name>#2, ...
"""
import sys
import pandas as pd

def read(path):
    d = pd.read_csv(path, dtype={"fail": str})  # fail is empty in all rows if every point passes
    if "fail" in d and d.fail.fillna("").str.endswith("HB;HS").all():
        print(f"{path} was made without HiggsTools: the Higgs searches are not applied")
        d["fail"] = d.fail.str.replace(";?HB;HS$", "", regex=True).replace("", None)
    return d


t, r = (read(p) for p in sys.argv[1:3])
if "fail" in t:
    t = t[t.fail.isna()]
r["allowed"] = r.fail.isna() & (r.chi2_acc <= r.ordering.map(t.groupby("ordering").chi2_acc.min()) + 10)
r = r.set_index("name")
old = r[r["size"] == 0]
assert old.allowed.all(), "the points must be reported points"
for size, new in r.groupby("size"):
    o = old.loc[new.index]
    print(f"\ncorrections up to {size:.0%}; largest change of log10 of the scale {(new.lgLc - o.lgLc).abs().max():.2g}")
    for name, rate, limit in ("MEG II", "mu_e_g", 6e-14), ("Mu2e", "CR_Al", 8.4e-17):
        i = o[rate] >= limit
        x, y = new[i], o[i]
        q = x[rate] / y[rate]
        print(f"  {name}: {i.sum()} points; remain {(x[rate] >= limit).mean():.1%}; also allowed {((x[rate] >= limit) & x.allowed).mean():.1%}; "
              f"ratio {q.min():.2f}-{q.max():.2f}; failed cuts {x.fail.dropna().str.split(';').explode().value_counts().to_dict()}, "
              f"chi2 only {(x.fail.isna() & ~x.allowed).sum()}")
    h = (o.mu_e_g >= 6e-14) & (o.lgLc >= 19)
    k = h & (new.mu_e_g >= 6e-14) & (new.lgLc >= 19) & new.allowed
    print(f"  MEG II and 1e19 GeV: {k.sum()} of {h.sum()} keep both and are allowed", k.groupby(new.ordering).sum().to_dict())
    if new.index.str.contains("#").all():
        n = k.groupby([new.index.str.split("#").str[1], new.ordering]).sum().unstack()
        print(f"  per draw ({len(n)} draws): {n.sum(axis=1).mean():.1f} +- {n.sum(axis=1).std():.1f}; smallest number by ordering {n.min().to_dict()}")
