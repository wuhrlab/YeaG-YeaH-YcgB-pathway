"""Native SEC-MS: the in-run mass calibrations and their precision, and the apparent masses quoted in the text
("a calibration on 21 reference complexes of 24 to 900 kDa, with a precision of 1.3-fold"; "YeaG elutes at an apparent 95 kDa
without added nucleotide and at 75 kDa with ATPgS, against a monomer mass of 74.5 kDa, while HslU moves from 69 kDa to 289 kDa";
50 and 66 fractions).

Calibration as in code/supplementary_figures/sec_loading_scale_and_apparent_mass.py: for each reference complex the centre of the
points above half maximum around the apex of its profile; references above 900 kDa or with the apex in the last fraction of the
range are left out; straight line of log10(mass) against fraction. The precision is the residual standard deviation of that fit
(n - 2 degrees of freedom) as a factor, on the tables as measured and on the tables with the loading scale divided out.

Reads   data/processed/sec/sec_raw_quantity_by_fraction.csv, sec_atp_raw_quantity_by_fraction.csv and the intermediates
        pm_atp_fraction_scale.csv, pm_atp_protein_shift.csv (run code/supplementary_figures/sec_loading_scale_and_apparent_mass.py first)
Prints  the numbers; nothing is written.

Usage:  python -I -B code/statistics_in_text/sec_calibration_precision.py
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

# reference complexes and their masses (kDa), the list of the analysis script
REF = [("aceE", 5000), ("rplB", 1500), ("rpsB", 900), ("groEL", 800), ("glnA", 620), ("rpoB", 390), ("katG", 320), ("clpP", 300), ("pykF", 200), ("serA", 176),
       ("gapA", 143), ("pfkA", 140), ("ppa", 117), ("gnd", 102), ("icd", 92), ("eno", 91), ("fusA", 78), ("talB", 70), ("mdh", 65), ("tpiA", 54), ("tufA", 43), ("pgk", 41), ("adk", 24)]


def centre(y, xs):
    """Apex fraction and centre of the points above half maximum around the apex."""
    i = int(np.argmax(y)); lo = hi = i
    while lo > 0 and y[lo - 1] > 0.5 * y[i]: lo -= 1
    while hi < len(y) - 1 and y[hi + 1] > 0.5 * y[i]: hi += 1
    return xs[i], float(np.average(np.array(xs)[lo:hi + 1], weights=y[lo:hi + 1]))


def calibration(tab, xs, label):
    pts = []
    for g, mw in REF:
        if g not in tab.index: continue
        apex, c = centre(tab.loc[g, xs].values.astype(float), xs)
        if mw <= 900 and apex != xs[-1]: pts.append((g, mw, c))
    x = np.array([c for _, _, c in pts]); y = np.log10([m for _, m, _ in pts])
    sl, ic = np.polyfit(x, y, 1); sd = float((y - (ic + sl * x)).std(ddof=2))
    print(f"  {label}: {len(pts)} references of {min(m for _, m, _ in pts):g} to {max(m for _, m, _ in pts):g} kDa; log10(kDa) = {ic:.2f} {sl:+.4f} * fraction; "
          f"residual SD {sd:.2f} log10 units = factor {10 ** sd:.2f}")


q0 = pd.read_csv(paths.data("sec", "sec_atp_raw_quantity_by_fraction.csv"), index_col=0); q0.columns = q0.columns.astype(int)
o0 = pd.read_csv(paths.data("sec", "sec_raw_quantity_by_fraction.csv"), index_col=0); o0.columns = o0.columns.astype(int)
print(f"fractions: without added nucleotide {o0.shape[1]} ({o0.columns.min()} to {o0.columns.max()}), with ATPgS {q0.shape[1]} ({q0.columns.min()} to {q0.columns.max()})")
sc = pd.read_csv(paths.need(paths.intermediate("pm_atp_fraction_scale.csv")), index_col=0)
q, o = q0.copy(), o0.copy()
for f in sc.index:
    if f in q.columns and np.isfinite(sc.log10_scale_atpgs[f]): q[f] = q0[f] / 10 ** sc.log10_scale_atpgs[f]
    if f in o.columns and np.isfinite(sc.log10_scale_noatp[f]): o[f] = o0[f] / 10 ** sc.log10_scale_noatp[f]
SOL, OSOL = list(range(17, int(q0.columns.max()) + 1)), list(range(15, 46))        # fractions used for the calibration of each run
print("calibration, tables as measured:")
calibration(q0, SOL, "with ATPgS, fractions 17-66"); calibration(o0, OSOL, "without added nucleotide, fractions 15-45")
print("calibration, loading scale divided out (the calibration of Supplementary Fig. S6):")
calibration(q, SOL, "with ATPgS, fractions 17-66"); calibration(o, OSOL, "without added nucleotide, fractions 15-45")
S = pd.read_csv(paths.need(paths.intermediate("pm_atp_protein_shift.csv"))).set_index("gene")
print("apparent mass of the main peak (kDa), loading scale divided out:")
for g in ("yeaG", "yeaH", "ycgB", "hslU"):
    print(f"  {g[0].upper() + g[1:]}: monomer {S.monomer_kDa[g]:.1f}; without added nucleotide {S.kDa_noatp[g]:.0f}; with ATPgS {S.kDa_atpgs[g]:.0f}; hexamer {6 * S.monomer_kDa[g]:.0f}")
