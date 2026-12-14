"""Supplementary Fig. S6, the two panels: native SEC-MS without added nucleotide (50 fractions) and with ATPgS (65 fractions,
numbered 2 to 66; sample 1 is the lysate that was loaded and is not used).
The 21-reference in-run calibrations for both runs; profiles with the per-fraction loading scale divided out; the void is not
drawn (fractions from 17 in both runs); HslU is drawn as the positive control for the nucleotide.
draw(axL, axR) draws into two axes and returns the table behind the panels. Inputs, nothing recomputed that an analysis script wrote:
  data/processed/sec/sec_raw_quantity_by_fraction.csv, sec_atp_raw_quantity_by_fraction.csv   raw quantity per protein and fraction
  output/intermediate/pm_atp_fraction_scale.csv     loading scale per fraction
  output/intermediate/pm_atp_calibration.csv        calibrations of the corrected tables
  output/intermediate/pm_atp_protein_shift.csv      main-peak apparent mass (kDa_noatp, kDa_atpgs), monomer masses
  (the three intermediates are written by sec_loading_scale_and_apparent_mass.py)
Each profile is divided by its maximum over the fractions drawn. Filled triangle = main peak; open triangle and dotted line =
monomer mass (module proteins); dashed lines = YeaG hexamer and HslU hexamer.
"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
INK, MUTED, FAINT, GRID = "#0b0b0b", "#52514e", "#9b9a95", "#e6e5e1"
PROT = {"yeaG": "#eda100", "yeaH": "#2a78d6", "ycgB": "#c1272d"}; CTRL = "hslU"; CTRLC = "#52514e"
FIRST_OLD, FIRST_NEW = 17, 17   # earlier run: fractions 1-16 were acquired with a 70-min method, 17-50 with a 33-min method (raw headers); drawn from 17


def draw(axL, axR, fs=1.0):
    q0 = pd.read_csv(paths.data("sec", "sec_atp_raw_quantity_by_fraction.csv"), index_col=0); q0.columns = q0.columns.astype(int)
    o0 = pd.read_csv(paths.data("sec", "sec_raw_quantity_by_fraction.csv"), index_col=0); o0.columns = o0.columns.astype(int)
    sc = pd.read_csv(paths.need(paths.intermediate("pm_atp_fraction_scale.csv")), index_col=0); S = pd.read_csv(paths.need(paths.intermediate("pm_atp_protein_shift.csv"))).set_index("gene")
    _c = pd.read_csv(paths.need(paths.intermediate("pm_atp_calibration.csv"))).set_index("run")
    cal = dict(new=(float(_c.intercept["ATPgS"]), float(_c.slope["ATPgS"])), old=(float(_c.intercept["no added nucleotide"]), float(_c.slope["no added nucleotide"])),
               n=(int(_c.n_references["ATPgS"]), int(_c.n_references["no added nucleotide"])))
    assert cal["n"] == (21, 21), cal
    q, o = q0.copy(), o0.copy()
    for f in sc.index:
        if f in q.columns and np.isfinite(sc.log10_scale_atpgs[f]): q[f] = q0[f] / 10 ** sc.log10_scale_atpgs[f]
        if f in o.columns and np.isfinite(sc.log10_scale_noatp[f]): o[f] = o0[f] / 10 ** sc.log10_scale_noatp[f]
    COLO = [c for c in sorted(o.columns) if c >= FIRST_OLD]; COLN = [c for c in sorted(q.columns) if c >= FIRST_NEW]
    assert COLO[-1] == 50 and COLN[-1] == 66, (COLO[-1], COLN[-1])
    MONO = {g: float(S.loc[g, "monomer_kDa"]) for g in list(PROT) + [CTRL]}; rows = []
    for ax, run, tab, cols, (ic, sl), kcol, lab in [(axL, "no added nucleotide", o, COLO, cal["old"], "kDa_noatp", "no added nucleotide"),
                                                   (axR, "ATPgS", q, COLN, cal["new"], "kDa_atpgs", "+ ATPγS")]:
        f_of = lambda m_, ic=ic, sl=sl: (np.log10(np.maximum(np.asarray(m_, float), 1e-9)) - ic) / sl
        m_of = lambda f_, ic=ic, sl=sl: 10 ** (ic + sl * np.asarray(f_, float))
        for g, c in list(PROT.items()) + [(CTRL, CTRLC)]:
            ctrl = g == CTRL; y = tab.loc[g].reindex(cols).fillna(0).astype(float); yn = y / y.max()
            ax.plot(cols, yn, color=c, lw=1.0 if ctrl else 1.6, ls=(0, (5, 1.5)) if ctrl else "-", label="HslU (control)" if ctrl else g, zorder=2 if ctrl else 3)
            fp = float(f_of(float(S.loc[g, kcol]))); ax.plot([fp], [1.03], marker="v", ms=4.2 * fs, color=c, clip_on=False, zorder=4)
            if not ctrl:
                fm = float(f_of(MONO[g])); ax.axvline(fm, ls=(0, (1, 2)), color=c, lw=.9, alpha=.75, zorder=1)
                ax.plot([fm], [-.035], marker="^", ms=4.2 * fs, mfc="white", mec=c, mew=.9, clip_on=False, zorder=4)
            rows += [dict(run=run, gene=g, fraction=int(f), apparent_kDa=float(m_of(f)), signal=float(v), signal_over_max=float(w)) for f, v, w in zip(cols, y.values, yn.values)]
            rows.append(dict(run=run, gene=g, fraction=np.nan, apparent_kDa=float(S.loc[g, kcol]), signal=np.nan, signal_over_max=np.nan,
                             note=f"main peak at fraction {fp:.2f}; monomer {MONO[g]:.1f} kDa at fraction {float(f_of(MONO[g])):.2f}"))
        for g, txt in [("yeaG", "YeaG$_6$"), (CTRL, "HslU$_6$")]:
            hx = float(f_of(6 * MONO[g])); ax.axvline(hx, ls=(0, (4, 3)), color=MUTED if g == "yeaG" else FAINT, lw=.9, zorder=1)
            ax.text(hx, 1.10, txt, fontsize=6.0 * fs, color=MUTED, ha="right" if g == "yeaG" else "left")
            rows.append(dict(run=run, gene=g, fraction=np.nan, apparent_kDa=6 * MONO[g], signal=np.nan, signal_over_max=np.nan, note=f"hexamer position at fraction {hx:.2f}"))
        s2 = ax.secondary_xaxis("top", functions=(m_of, f_of)); s2.set_xticks([1000, 200, 50, 10]); s2.set_xticklabels(["1000", "200", "50", "10"], fontsize=5.8 * fs)
        s2.tick_params(length=2, pad=1); s2.set_xlabel("apparent mass (kDa)", fontsize=6.4 * fs, labelpad=1)
        ax.set_xlabel("fraction", fontsize=7 * fs); ax.set_xlim(cols[0] - 1, cols[-1] + 1); ax.set_ylim(0, 1.16)
        ax.tick_params(labelsize=6.6 * fs, colors=MUTED)
        for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
        for s_ in ("left", "bottom"): ax.spines[s_].set_color(GRID)
        ax.text(.985, .60 if ax is axL else .97, lab, transform=ax.transAxes, fontsize=6.2 * fs, color=MUTED, ha="right", va="top")
    axL.set_ylabel("peak-normalised intensity", fontsize=7 * fs); axL.legend(fontsize=6.2 * fs, frameon=False, loc="upper right"); axR.set_yticklabels([])
    return pd.DataFrame(rows), cal
