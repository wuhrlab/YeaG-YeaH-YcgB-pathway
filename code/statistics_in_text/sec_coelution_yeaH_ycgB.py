"""YeaH against YcgB (and YeaG) in the two native SEC runs, against the background of all proteins
(text: "YeaH and YcgB, which are predicted to bind each other, do not co-elute either").
Tables and loading-scale correction exactly as in Supplementary Fig. S6 (code/supplementary_figures/sec_panels.py).

Reads   data/processed/sec/sec_raw_quantity_by_fraction.csv, sec_atp_raw_quantity_by_fraction.csv and the intermediates
        pm_atp_fraction_scale.csv, pm_atp_calibration.csv (run code/supplementary_figures/sec_loading_scale_and_apparent_mass.py first)
Prints  apex fractions, profile correlations with their rank among all proteins, and the share of each protein's signal under
        the main peak of the other.

Usage:  python -I -B code/statistics_in_text/sec_coelution_yeaH_ycgB.py
"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
q0 = pd.read_csv(paths.data("sec", "sec_atp_raw_quantity_by_fraction.csv"), index_col=0); q0.columns = q0.columns.astype(int)
o0 = pd.read_csv(paths.data("sec", "sec_raw_quantity_by_fraction.csv"), index_col=0); o0.columns = o0.columns.astype(int)
sc = pd.read_csv(paths.need(paths.intermediate("pm_atp_fraction_scale.csv")), index_col=0)
_c = pd.read_csv(paths.need(paths.intermediate("pm_atp_calibration.csv"))).set_index("run")
cal = dict(new=(float(_c.intercept["ATPgS"]), float(_c.slope["ATPgS"])), old=(float(_c.intercept["no added nucleotide"]), float(_c.slope["no added nucleotide"])))
q, o = q0.copy(), o0.copy()
for f in sc.index:
    if f in q.columns and np.isfinite(sc.log10_scale_atpgs[f]): q[f] = q0[f] / 10 ** sc.log10_scale_atpgs[f]
    if f in o.columns and np.isfinite(sc.log10_scale_noatp[f]): o[f] = o0[f] / 10 ** sc.log10_scale_noatp[f]
MONO = {"yeaG": 74.5, "yeaH": 49.4, "ycgB": 60.8}
for name, tab, (ic, sl), lo_sol in [("no added nucleotide", o, cal["old"], 24), ("ATPgS", q, cal["new"], 27)]:
    kda = lambda f: 10 ** (ic + sl * f); fof = lambda m_: (np.log10(m_) - ic) / sl
    cols = [c for c in sorted(tab.columns) if c >= 17]
    T = tab[cols].fillna(0).astype(float)
    T = T[(T > 0).sum(1) >= 5]                                   # proteins seen in at least 5 of the drawn fractions
    print(f"\n===== {name}: fractions {cols[0]}-{cols[-1]}, {len(T)} proteins with >= 5 fractions; calibration log10(kDa) = {ic} {sl}*f")
    print(f"  expected positions: YeaH monomer f{fof(49.4):.1f}, YcgB monomer f{fof(60.8):.1f}, YeaH:YcgB 1:1 (110.2 kDa) f{fof(110.2):.1f}, YeaG monomer f{fof(74.5):.1f}")
    apex = T.idxmax(1)
    for g in ("yeaG", "yeaH", "ycgB"):
        y = T.loc[g]; yn = y / y.max(); a = int(apex[g]); cen = float((np.array(cols) * y).sum() / y.sum())
        near = " ".join(f"{c}:{yn[c]:.2f}" for c in cols if a - 6 <= c <= a + 6)
        print(f"  {g}: apex f{a} ({kda(a):.0f} kDa at the fraction centre; monomer {MONO[g]} kDa); proteins with the same apex fraction: {(apex == a).sum()} ({100*(apex == a).mean():.0f} %), within +-1: {((apex - a).abs() <= 1).sum()} ({100*((apex - a).abs() <= 1).mean():.0f} %)\n      profile/max around the apex: {near}")
    for win_name, win in [("all drawn fractions", cols), (f"soluble range, fractions >= {lo_sol}", [c for c in cols if c >= lo_sol])]:
        W = T[win]; W = W[(W > 0).sum(1) >= 4]; Z = W.sub(W.mean(1), axis=0); Z = Z.div(np.sqrt((Z ** 2).sum(1)), axis=0)
        print(f"  -- Pearson r of profiles over {win_name} (n = {len(W)} proteins)")
        for a_, b_ in [("yeaH", "ycgB"), ("yeaG", "ycgB"), ("yeaG", "yeaH")]:
            ra = Z.dot(Z.loc[a_]).drop(a_); rb = Z.dot(Z.loc[b_]).drop(b_); r = float(ra[b_])
            print(f"     {a_}-{b_}: r = {r:+.2f}; among all partners of {a_}: rank {int((ra > r).sum()) + 1} of {len(ra)} ({100 * (ra < r).mean():.0f}th pct); among all partners of {b_}: rank {int((rb > rb[a_]).sum()) + 1} of {len(rb)} ({100 * (rb < rb[a_]).mean():.0f}th pct)")
        R = Z.sample(n=min(600, len(Z)), random_state=0); C = R.values @ R.values.T; iu = np.triu_indices_from(C, 1)
        print(f"     background, random protein pairs: median r {np.median(C[iu]):+.2f}, p75 {np.percentile(C[iu],75):+.2f}, p90 {np.percentile(C[iu],90):+.2f}, p95 {np.percentile(C[iu],95):+.2f}")
    # share of each protein's signal under the other's main peak (apex +-1)
    for a_, b_ in [("yeaH", "ycgB"), ("ycgB", "yeaH")]:
        pa = int(apex[b_]); w = [c for c in cols if abs(c - pa) <= 1]; s = T.loc[a_, w].sum() / T.loc[a_].sum()
        bg = (T[w].sum(1) / T.sum(1)); print(f"  share of {a_} signal in the main peak of {b_} (f{pa}+-1): {s:.2f}; background proteins: median {bg.median():.2f}, p75 {bg.quantile(.75):.2f}, p90 {bg.quantile(.9):.2f} ({100*(bg < s).mean():.0f}th pct)")
