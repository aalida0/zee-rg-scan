# zee-rg-scan

A C program that scans the parameter space of the **Zee model** of neutrino masses. For each parameter point, it computes

- the neutrino masses and mixings, and the Yukawa couplings that reproduce the oscillation data (NuFIT 7.0),
- charged-lepton flavour violation: `mu -> e gamma`, `mu -> 3e`, `mu-e` conversion in gold and aluminium, `tau -> l gamma`, `tau -> 3l`, `h -> l l'`,
- electroweak precision data, lepton universality, magnetic and electric dipole moments, B physics,
- limits from Higgs measurements and searches (HiggsTools) and from slepton searches,
- the **consistency scale**: the highest energy up to which the scalar potential stays perturbative, unitary and bounded from below under the one-loop renormalisation-group evolution, up to 10^19 GeV.

It is the code of the paper

> A. Alida and M. Gouighri, *Charged-lepton flavour violation and high-scale consistency in the Zee model* (2026).

The lepton Yukawa couplings follow the texture of Herrero-García, Ohlsson, Riad and Wirén, [arXiv:1701.05345](https://arxiv.org/abs/1701.05345). The conventions are those of Sec. 2 of our paper.

## 1. Install

You need Linux, `make`, a C and a C++17 compiler and the [GNU Scientific Library](https://www.gnu.org/software/gsl/). On Ubuntu:

    sudo apt install build-essential libgsl-dev

**Oscillation data.** The tables of NuFIT 7.0 are not part of this repository. Download the two chi2 tables with atmospheric data (`TByes`) from [nu-fit.org](http://www.nu-fit.org), one for each mass ordering, and unpack them (`unxz`) into one folder. The program looks for

    v70.release-TByes-NO.txt
    v70.release-TByes-IO.txt

in the folder `nufit/` of this directory. To use another folder, give its path:

    export ZEE_NUFIT=/path/to/the/tables

**The program.** In this directory:

    make

This gives a program `./zee` that evaluates parameter points without the Higgs searches. In this case `HB` and `HS` always appear in the last output column, which lists the failed constraints.

**Higgs searches.** The scan itself needs [HiggsTools](https://gitlab.com/higgsbounds/higgstools) 1.3 and its two data sets:

    git clone -b v1.3 https://gitlab.com/higgsbounds/higgstools.git
    cmake -S higgstools -B higgstools/build -DCMAKE_BUILD_TYPE=Release -DHiggsTools_BUILD_SHARED_LIBS=ON \
          -DHiggsTools_BUILD_EXAMPLES=OFF -DHiggsTools_BUILD_TESTING=OFF
    cmake --build higgstools/build -j4
    cmake --install higgstools/build --prefix $HOME/higgstools

    git clone https://gitlab.com/higgsbounds/hbdataset.git
    git -C hbdataset checkout 3539f9adf3724f8752701208bf059d1658824cd2
    git clone -b v1.1 https://gitlab.com/higgsbounds/hsdataset.git

    make clean
    make HIGGSTOOLS=$HOME/higgstools
    export ZEE_HBDATASET=$PWD/hbdataset ZEE_HSDATASET=$PWD/hsdataset

## 2. First run

`examples/benchmarks.csv` contains the ten benchmark points of the paper, and `examples/no5_variants.csv` the variants NO5a and NO5b of the point NO5. Evaluate them with

    ./zee eval config/inputs.cfg examples/benchmarks.csv > benchmarks_out.csv

For the first point, IO1, you should find

| column | value | meaning |
|---|---|---|
| `mu_e_g` | 1.497e-13 | Br(mu -> e gamma) |
| `mu_3e` | 8.216e-16 | Br(mu -> 3e) |
| `CR_Al` | 3.133e-17 | mu-e conversion rate in aluminium |
| `lgLc` | 14.473 | log10 of the consistency scale in GeV |

## 3. The commands

**`./zee eval <settings> <points.csv>`** evaluates given points and writes one line per point. The input needs a header with `name`, `ordering` (`NO` or `IO`) and the 25 parameters, in any order, as in `examples/benchmarks.csv`. Other columns are ignored, so the output of a scan can be used directly.

**`./zee flow <settings> <points.csv>`** writes the running of the quartic couplings of given points for the 18 boundary choices, also with a shifted `lambda_1`.

**`./zee refit <settings> <points.csv>`** reconstructs the Yukawa couplings of given points again after random corrections of up to 1%, 5% and 10% to every term of the neutrino mass matrix, one draw per point and size. It evaluates all observables again and gives the LFV rates, the consistency scale and the failed constraints. The random numbers depend only on the name of the point, so further draws are made by repeating a point under the names `<name>#1`, `<name>#2` and so on. `python3 analysis/neutrino_refit_table.py table.csv refit.csv` adds the selection of the reported sample (chi2 within 10 of the smallest value) and prints Table 7 of the paper (it needs `pip install pandas`). The Higgs searches need HiggsTools here too.

`examples/mueg_1e19_points.csv` contains the 42 points within MEG II reach that are consistent up to 10^19 GeV. Their 50 draws of Sec. 6.2 are

    awk -F, -v OFS=, 'NR==1 {print; next} {n=$1; for (k=0; k<50; k++) {$1=n "#" k; print}}' examples/mueg_1e19_points.csv > draws.csv
    ./zee refit config/inputs.cfg draws.csv > refit.csv
    ./zee eval config/inputs.cfg examples/benchmarks.csv > table.csv
    python3 analysis/neutrino_refit_table.py table.csv refit.csv

The benchmark points contain the smallest chi2 of each ordering, so they can replace the full table here. Without HiggsTools the Higgs searches are left out, which does not change this result. This takes about five minutes.

**`./zee amp <settings> <points.csv>`** writes the terms of the `mu-e` conversion amplitude in aluminium: dipole, photon monopole of the neutral and of the charged scalars, Z penguin and Higgs penguins (Appendix C of the paper).

**`./zee scan <settings> <chunk> <sets> <directory>`** makes a scan. A scan is divided into chunks that run independently. Each chunk draws `<sets>` input parameter sets per mass ordering, and each set gives two parameter points. For example, 100 chunks on 8 cores:

    mkdir -p out
    seq 0 99 | xargs -P8 -I{} ./zee scan config/inputs.cfg {} 1000 out
    (head -1 out/chunk_000000.csv; tail -qn +2 out/chunk_*.csv) > scan.csv

The random numbers depend only on the chunk number, so a chunk gives the same result on every machine. The paper uses 500 chunks with 5000 sets per ordering. That scan was made with an earlier version of this code. Details of the optimiser input have changed since then, so a new scan gives slightly different optimised quartics. The published table contains the points of that scan, evaluated again after these changes.

For each chunk, the program writes

- `chunk_<k>.csv`: all points with a consistency scale of at least 10^12 GeV. The last column, `fail`, lists the constraints that a point violates. It is empty if all are satisfied.
- `chunk_<k>.txt`: the version of the code, all settings, and the number of points rejected by each constraint.

The reported sample of the paper needs one more step: keep the rows with an empty `fail` whose `chi2_acc` is at most 10 above the smallest value of the same ordering (2.47 for NO, 16.69 for IO). The limits 16 and 30 in `config/inputs.cfg` are only preliminary.

## 4. Settings and output

All constants, experimental limits and scan ranges are in `config/inputs.cfg`, with their sources. To use another limit, change it there.

The most important columns of the output are:

| columns | meaning |
|---|---|
| `f_et` ... `lamh` | the 25 input parameters (Table 1 of the paper); `lamh` is lambda_h, `M33` and `MHp` are in GeV |
| `m1`, `m2`, `mH`, `mA`, `mu`, `cba` | scalar masses and trilinear coupling in GeV, cos(beta - alpha) |
| `sum_mnu`, `m_ee`, `m_beta` | sum of the neutrino masses and effective masses in eV |
| `chi2_acc` | chi2 of the oscillation data, universality, S, T, U and the muon g-2 |
| `mu_e_g`, `mu_3e`, `CR_Au`, `CR_Al`, `tau_3mu`, `tau_e2mu`, `h_mutau`, `h_etau` | LFV branching ratios and conversion rates |
| `tau_e_g`, `tau_mu_g`; `..._ximax` | tau -> l gamma; largest rate over the variation of the H+ W- gamma diagrams |
| `tau_e_g_xi0`, `tau_e_g_xim1` | tau -> e gamma without the H+ W- gamma diagrams, and with their opposite sign |
| `mu_3e_flip`, `CR_Au_flip` | the rates with the opposite sign of the charged-scalar photon monopole (Sec. 6.6 of the paper) |
| `lgLc` | log10 of the consistency scale in GeV: the minimum of the 18 columns `lgL_tree` ... `lgL_PS_gsm` |
| `lgLc_l1_m1` ... `lgLc_all_p2` | the scale after a shift of matched quartics by -2, -1, +1 or +2 times the size of the matching correction |
| `lgLc_2loop` | the scale with two-loop running |
| `dy_margin`, `dy_untested` | slepton searches: signal over its limit (excluded from 1); number of charged scalars above 500 GeV with a leptonic branching ratio of at most 5%, which these searches do not test |
| `HB_ratio`, `HS_dchi2` | HiggsBounds ratio (excluded above 1) and HiggsSignals chi2 minus that of the Standard Model |

The comments in `src/zee.h` describe the remaining columns.

## Files

| | |
|---|---|
| `src/main.c` | the program and its commands |
| `src/scan.c` | sampling and optimisation |
| `src/model.c` | settings, scalar spectrum and couplings |
| `src/neutrino.c` | oscillation data and neutrino masses |
| `src/lepton_flavour_violation.c` | LFV decays, mu-e conversion and dipole moments |
| `src/low_energy.c` | electroweak precision data, universality, B physics, slepton searches |
| `src/higgstools.cpp` | interface to HiggsTools |
| `src/constraints.c` | the list of constraints |
| `src/matching.c` | one-loop matching |
| `src/consistency_scale.c`, `two_loop_beta.c` | evolution, unitarity, boundedness from below, consistency scale; two-loop terms |
| `src/vacuum.c` | electroweak vacuum |
| `src/quadrature.c` | numerical integration |
| `config/inputs.cfg` | constants, limits and scan ranges |
| `examples/` | the ten benchmark points, the variants of NO5, the 42 points within MEG II reach that are consistent up to 10^19 GeV |
| `analysis/neutrino_refit_table.py` | Table 7 of the paper |

## Licence

GNU General Public License, version 3 or later (see `LICENSE`). The program is linked to the GNU Scientific Library and HiggsTools, which use the same licence.

## Please cite

the paper above, and the external data and programs that the results rest on: NuFIT 7.0 ([arXiv:2612.27390](https://arxiv.org/abs/2612.27390)) and HiggsTools ([arXiv:2210.09332](https://arxiv.org/abs/2210.09332)).

Questions: amine.alida@cern.ch
