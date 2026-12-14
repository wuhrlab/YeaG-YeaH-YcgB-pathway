"""Native SEC-MS, the two runs (without added nucleotide, 50 fractions; with ATPgS, 65 fractions numbered 2 to 66, sample 1 is the
lysate that was loaded and is not used): per-fraction loading scale,
in-run mass calibration and apparent mass of the main peak of every protein (Supplementary Fig. S6, step 1).

Each run is put on its own in-run mass calibration (reference complexes REF; centre of the points above half maximum around the
apex; references above 900 kDa or with the apex in the last fraction are left out), so the two runs share an apparent-mass axis.
Per-fraction loading scale: both runs show a comb in the apex counts, so a scale per fraction is estimated from the median local
curvature of all log profiles (ridge solution, smooth components left alone) and divided out; the per-protein results are given
on the corrected tables and also as measured.
Per protein: apparent mass of the main peak in each run, shift scored against proteins of similar size (local background), and
the shift of the whole signal distribution inside 16-1000 kDa.

Reads   data/processed/sec/sec_atp_raw_quantity_by_fraction.csv, data/processed/sec/sec_raw_quantity_by_fraction.csv
        (quantity per protein and fraction of the two runs), data/processed/annotation/ecoli_k12_MG1655_UP000000625.fasta
        (monomer masses)
Writes  output/intermediate/pm_atp_fraction_scale.csv   log10 loading scale per fraction, both runs
        output/intermediate/pm_atp_protein_shift.csv    per protein: main-peak apparent mass in both runs, monomer mass, shifts
        output/intermediate/pm_atp_calibration.csv      intercept and slope of log10(kDa) against fraction and the number of
                                                        references, both runs, corrected tables, as printed (2 and 4 decimals)

Usage:  python -I -B code/supplementary_figures/sec_loading_scale_and_apparent_mass.py
"""
import os, sys, re, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
FASTA = paths.data("annotation", "ecoli_k12_MG1655_UP000000625.fasta")
q0 = pd.read_csv(paths.data("sec", "sec_atp_raw_quantity_by_fraction.csv"), index_col=0); q0.columns = q0.columns.astype(int)
o0 = pd.read_csv(paths.data("sec", "sec_raw_quantity_by_fraction.csv"), index_col=0); o0.columns = o0.columns.astype(int)
LAST = int(q0.columns.max()); SOL = list(range(17, LAST + 1)); OSOL = list(range(15, 46)); COLN = list(range(11, LAST + 1)); COLO = list(range(7, 51))
AVG = dict(G=57.0513, A=71.0779, S=87.0773, P=97.1152, V=99.1311, T=101.1039, C=103.1429, L=113.1576, I=113.1576, N=114.1026, D=115.0874, Q=128.1292,
           K=128.1723, E=129.1140, M=131.1961, H=137.1393, F=147.1739, R=156.1857, Y=163.1733, W=186.2099)
def read_fasta():
    mono, acc2gene, desc, name, acc, d, seq = {}, {}, {}, None, None, None, []
    def flush():
        if name: mono[name] = (sum(AVG[a] for a in "".join(seq) if a in AVG) + 18.015) / 1000; acc2gene[acc] = name; desc[name] = d
    for line in open(FASTA):
        if line.startswith(">"):
            flush(); m = re.search(r"GN=(\S+)", line); name = m.group(1) if m else None; acc = line.split("|")[1]
            d = re.sub(r" OS=.*", "", line.split(" ", 1)[1]).strip(); seq = []
        else: seq.append(line.strip())
    flush(); return mono, acc2gene, desc
MONO, ACC2GENE, DESC = read_fasta()
REF = [("aceE", 5000), ("rplB", 1500), ("rpsB", 900), ("groEL", 800), ("glnA", 620), ("rpoB", 390), ("katG", 320), ("clpP", 300), ("pykF", 200), ("serA", 176),
       ("gapA", 143), ("pfkA", 140), ("ppa", 117), ("gnd", 102), ("icd", 92), ("eno", 91), ("fusA", 78), ("talB", 70), ("mdh", 65), ("tpiA", 54), ("tufA", 43), ("pgk", 41), ("adk", 24)]
def centre4(y, xs):
    i = int(np.argmax(y)); lo = hi = i
    while lo > 0 and y[lo - 1] > 0.5 * y[i]: lo -= 1
    while hi < len(y) - 1 and y[hi + 1] > 0.5 * y[i]: hi += 1
    return float(np.average(np.array(xs)[lo:hi + 1], weights=y[lo:hi + 1])), hi - lo + 1, y[lo:hi + 1].sum() / y.sum(), xs[i]
def calib(tab, xs):
    c = [(centre4(tab.loc[g, xs].values.astype(float), xs), mw) for g, mw in REF if g in tab.index]
    c = [(cc[0], mw) for cc, mw in c if mw <= 900 and cc[3] != xs[-1]]
    sl, ic = np.polyfit([a for a, _ in c], np.log10([m for _, m in c]), 1); return sl, ic, len(c)
def analyse(q, o, tag, verbose=True):
    sl, ic, nref = calib(q, SOL); slo, ico, nrefo = calib(o, OSOL)
    lmN = pd.Series(ic + sl * np.array(COLN), index=COLN); lmO = pd.Series(ico + slo * np.array(COLO), index=COLO)     # log10 apparent kDa per fraction
    if verbose: print(f"[{tag}] calibration +ATPgS: log10(kDa) = {ic:.2f} {sl:+.4f}*P (n {nref}); no ATP: {ico:.2f} {slo:+.4f}*f (n {nrefo}); 900 kDa = P{(np.log10(900)-ic)/sl:.1f} | f{(np.log10(900)-ico)/slo:.1f}; 20 kDa = P{(np.log10(20)-ic)/sl:.1f} | f{(np.log10(20)-ico)/slo:.1f}")
    rows = []
    for g in q.index.intersection(o.index):
        yn, yo = q.loc[g, SOL].values.astype(float), o.loc[g, OSOL].values.astype(float)
        if (yn > 0).sum() < 5 or (yo > 0).sum() < 5: continue
        cn, wn, fn, an = centre4(yn, SOL); co, wo, fo, ao = centre4(yo, OSOL)
        tn, to = q.loc[g, COLN], o.loc[g, COLO]; inN = (lmN >= np.log10(16)) & (lmN <= 3); inO = (lmO >= np.log10(16)) & (lmO <= 3)
        rows.append((g, an, ao, 10 ** (ic + sl * cn), 10 ** (ico + slo * co), wn, wo, fn, fo,
                     tn[lmN > np.log10(900)].sum() / tn.sum(), to[lmO > np.log10(900)].sum() / to.sum(),
                     tn[inN].sum() / tn.sum(), to[inO].sum() / to.sum(),
                     np.average(lmN[inN], weights=tn[inN]) if tn[inN].sum() > 0 else np.nan, np.average(lmO[inO], weights=to[inO]) if to[inO].sum() > 0 else np.nan))
    S = pd.DataFrame(rows, columns=["gene", "apex_atpgs", "apex_noatp", "kDa_atpgs", "kDa_noatp", "fwhm_atpgs", "fwhm_noatp", "peak_share_atpgs", "peak_share_noatp",
                                    "share_over900_atpgs", "share_over900_noatp", "share_16_1000_atpgs", "share_16_1000_noatp", "meanlog_atpgs", "meanlog_noatp"]).set_index("gene")
    S["monomer_kDa"] = [MONO.get(g, np.nan) for g in S.index]; S["protein"] = [DESC.get(g, "") for g in S.index]
    S["shift_peak"] = np.log10(S.kDa_atpgs / S.kDa_noatp); S["shift_dist"] = S.meanlog_atpgs - S.meanlog_noatp
    S["clean"] = (S.peak_share_atpgs >= .5) & (S.peak_share_noatp >= .5) & (S.fwhm_atpgs <= 5) & (S.fwhm_noatp <= 5)
    S["resolved"] = S.kDa_noatp.between(16, 900) & S.kDa_atpgs.between(16, 900) & (S.share_16_1000_atpgs >= .5) & (S.share_16_1000_noatp >= .5)
    # local background: clean proteins whose no-ATP apparent mass lies within 0.15 log10 units
    lm = np.log10(S.kDa_noatp); bg = S[S.clean]; lb = np.log10(bg.kDa_noatp).values; z, zd, nb, med = [], [], [], []
    for g in S.index:
        sel = (np.abs(lb - lm[g]) <= 0.15) & (bg.index != g); v = bg.shift_peak.values[sel]; vd = bg.shift_dist.values[sel]; vd = vd[np.isfinite(vd)]
        if sel.sum() < 30: z.append(np.nan); zd.append(np.nan); nb.append(int(sel.sum())); med.append(np.nan); continue
        m_, s_ = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v))); md, sdd = np.median(vd), 1.4826 * np.median(np.abs(vd - np.median(vd)))
        z.append((S.shift_peak[g] - m_) / s_); zd.append((S.shift_dist[g] - md) / sdd); nb.append(int(sel.sum())); med.append(m_)
    S["z_peak"], S["z_dist"], S["n_background"], S["background_median_shift"] = z, zd, nb, med
    return S, (sl, ic, slo, ico, lmN, lmO)
def wobble(tab, xs, lam=0.05, minfrac=8):
    """log10 loading scale per fraction: median over proteins of log y_f - mean(log y_f-1, log y_f+1), inverted with a ridge penalty."""
    t = tab.loc[(tab[xs] > 0).sum(axis=1) >= minfrac, xs]; L = np.log10(t.where(t > 0))
    d = np.array([(L[f] - 0.5 * (L[f - 1] + L[f + 1])).median() for f in xs[1:-1]]); d = d - np.median(d); m = len(xs); D = np.zeros((m - 2, m))
    for i in range(m - 2): D[i, i], D[i, i + 1], D[i, i + 2] = -0.5, 1, -0.5
    return pd.Series(np.linalg.solve(D.T @ D + lam * np.eye(m), D.T @ d), index=xs)
WN, WO = list(range(19, LAST + 1)), list(range(19, 46))                 # estimated beyond the void rise of each run only
sN, sO = wobble(q0, WN), wobble(o0, WO); q, o = q0.copy(), o0.copy(); q[WN] = q0[WN] / 10 ** sN; o[WO] = o0[WO] / 10 ** sO
def comb(tab, xs): a = tab.loc[(tab[xs] > 0).sum(axis=1) >= 5, xs].idxmax(axis=1).value_counts(); return " ".join(f"{f}:{a.get(f, 0)}" for f in xs)
print("per-fraction loading scale (log10), +ATPgS: " + " ".join(f"P{f}:{v:+.2f}" for f, v in sN.items())); print("  apex counts as measured: " + comb(q0, WN)); print("  apex counts corrected:   " + comb(q, WN))
print("per-fraction loading scale (log10), no ATP: " + " ".join(f"f{f}:{v:+.2f}" for f, v in sO.items())); print("  apex counts as measured: " + comb(o0, WO)); print("  apex counts corrected:   " + comb(o, WO))
pd.concat([sN.rename("log10_scale_atpgs"), sO.rename("log10_scale_noatp")], axis=1).rename_axis("fraction").to_csv(paths.intermediate("pm_atp_fraction_scale.csv"))
S, cal = analyse(q, o, "corrected"); S0, cal0 = analyse(q0, o0, "as measured"); sl, ic, slo, ico, lmN, lmO = cal
for c_ in ("kDa_atpgs", "kDa_noatp", "shift_peak", "shift_dist", "z_peak", "z_dist"): S[c_ + "_as_measured"] = S0[c_].reindex(S.index)
S.sort_values("z_peak", ascending=False).to_csv(paths.intermediate("pm_atp_protein_shift.csv"))
# the calibration of the corrected tables with the rounding of the line printed above (two and four decimals); read by the figure script
pd.DataFrame([dict(run="ATPgS", intercept=float(f"{ic:.2f}"), slope=float(f"{sl:+.4f}"), n_references=calib(q, SOL)[2]),
              dict(run="no added nucleotide", intercept=float(f"{ico:.2f}"), slope=float(f"{slo:+.4f}"), n_references=calib(o, OSOL)[2])]).to_csv(paths.intermediate("pm_atp_calibration.csv"), index=False)
pd.set_option("display.width", 320)
print("\nselected proteins (corrected tables):"); print(S.reindex(["yeaG", "ycgB", "yeaH", "hslU"])[["monomer_kDa", "kDa_noatp", "kDa_atpgs", "shift_peak", "z_peak", "shift_dist", "share_over900_noatp", "share_over900_atpgs"]].round(2).to_string())
