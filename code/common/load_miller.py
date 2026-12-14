"""Every beta-galactosidase (Miller) assay of the study, computed from the plate readings by each experiment's own conventions.

The files this module reads are in data/processed/beta_galactosidase/; they hold the wells of the strains reported in the paper.

| experiment | source here | wells per strain per timepoint | strains |
|---|---|---|---|
| 2025-07-10 | raw plate, `2025-07-10/` | 3 | WT and dyeaG, each with and without IPTG |
| 2025-07-17 | per-strain means only (`2025-means/`, Sheet1) | not recorded | WT, dyeaG, K116A, K426A |
| 2025-07-26 | raw plate, `2025-07-26/` | 3 | WT, dyeaG, dyeaH |
| 2025-11-16 | per-strain means only (Sheet3) | not recorded | WT, dyeaG, dycgB |
| 2026-02-19 | raw plate | 3 | WT, dyeaG |
| 2026-02-26 | raw plate | 3 | WT, dyeaG |
| 2026-04-07 | raw plate | 3 | WT, dyeaG, K116A, K426A, dyeaH, dycgB, dpepT |
| 2026-05-13 | raw plate | 3 | WT, dyeaG, dpepE, dygeY, dpepT |

Sheet2 of `2025-means/miller07172025andothers.xlsx` (2025-07-26) is the per-strain MEAN of the raw 07-26 plate; the
raw plate is used here, and `check()` asserts the two agree.

**2025-07-10** (WT and dyeaG, with and without IPTG) has no notebook; see its SPEC entry for the conventions applied.

**The three readings are TECHNICAL replicates, not biological ones.** They are three independently induced and sampled
subcultures of ONE overnight culture (a single culture grown from a single colony), which is why every experiment
carries a single OD600 per strain. They capture subculturing, induction and sampling variation - more than
pipetting - but share one biological origin, so **the biological unit is the experiment** and n counts
experiments, not readings.

CALCULATION, per experiment:
  1. blank: 04-07, 05-13 and 02-26 subtract each row's own `Blank`; 02-19 and 07-26 subtract the
     single blank recorded in the first row;
  2. MU = 1000 * (A420 - 1.75 * A550) / (t_min * V_mL * OD600), V = 1 mL, t_min per experiment;
  3. wells that an experiment's record sets to NaN would be listed in DROP below (none among the wells shipped).

SUMMARY STATISTIC. `rise` = mean MU at the last timepoint minus mean MU at t = 0; `pct_wt` = rise as a
percentage of the WT rise in the SAME experiment, which removes the 5-fold between-experiment difference in WT rise
and the differences in reaction time and endpoint. `sd_wells_pct` is the SD across the three
endpoint wells, each taken against the mean t = 0 and expressed on the same scale - technical.
"""
from pathlib import Path
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths

RAW = Path(paths.data("beta_galactosidase"))
V_ML = 1.0

# experiment -> files, layout, blank rule, reaction time (min), OD600
SPEC = {
    # No notebook for this run, so the time-rows conventions are used (blank from the first
    # row, V = 1 mL). Unlike every other run, the reaction time differs per well (~50 min with
    # IPTG, 106.75 min without) and is read per well; one OD600 per condition (the a600 file).
    "2025-07-10": dict(a420="millerassay07102025a420.csv", a550="millerassay07102025a550.csv",
                       layout="time_rows", blank="first_row",
                       time_file="millerassay07102025time.csv",
                       od_cond_file="millerassay07102025a600.csv"),
    "2025-07-26": dict(a420="miller07264201.csv", a550="miller07265501.csv", layout="time_rows",
                       blank="first_row", t=45.0, od_file="miller0726OD600.csv",
                       groups={"WT": [0, 1, 2], "YeaG KO": [3, 4, 5], "YeaH KO": [6, 7, 8]}),
    "2026-02-19": dict(a420="a420_1_02192026.csv", a550="a550_1_02192026.csv", layout="time_rows",
                       blank="first_row", t=32.0,
                       od={"WT": .443, "YeaG KO": .414}),
    "2026-02-26": dict(a420="a420_1.csv", a550="a550_1.csv", layout="strain_rows", blank="row",
                       t=46.0, od=[.401, .444]),
    "2026-04-07": dict(a420="a420_040726.csv", a550="a550_040726.csv", layout="strain_rows",
                       blank="row", t=41.0, od=[.446, .442, .423, .425, .427, .452, .435]),
    "2026-05-13": dict(a420="a420_051326.csv", a550="a550_051326.csv", layout="strain_rows",
                       blank="row", t=37.0, od=[.398, .408, .386, .396, .390]),
}
# (experiment, strain as written, time, well index) that the experiment's notebook sets to NaN
DROP = []                                                 # none among the wells shipped
MEANS = {"Sheet1": "2025-07-17", "Sheet3": "2025-11-16"}

# names as written -> one spelling
CANON = {"wt": "WT", "yeag ko": "ΔyeaG", "yeag": "ΔyeaG", "yeah ko": "ΔyeaH",
         "ycgb ko": "ΔycgB", "ycgb": "ΔycgB",
         "yeag aaa+ mutant": "yeaG(K116A)", "yeag k116a": "yeaG(K116A)",
         "yeag kinase mutant": "yeaG(K426A)", "yeag k426a": "yeaG(K426A)",
         "pept ko": "ΔpepT", "pept": "ΔpepT", "pepe": "ΔpepE",
         "ygey": "ΔygeY",
         "wt iptg+": "WT", "wt iptg-": "WT, no IPTG",
         "yeag ko iptg+": "ΔyeaG", "yeag ko iptg-": "ΔyeaG, no IPTG"}


def _wells(exp):
    """Long table of per-well Miller units for one raw plate: strain, time_min, well, miller."""
    s, d = SPEC[exp], RAW / exp
    a420 = pd.read_csv(d / s["a420"], index_col=0)
    a550 = pd.read_csv(d / s["a550"], index_col=0)
    rows = []
    if s["layout"] == "strain_rows":                  # rows strains, columns time.replicate
        for a in (a420, a550):
            a.index = a.index.astype(str).str.strip()
        b420, b550 = a420.pop("Blank"), a550.pop("Blank")
        mu = 1000 * ((a420.sub(b420, axis=0)) - 1.75 * (a550.sub(b550, axis=0))) \
            .div(s["t"] * V_ML * pd.Series(s["od"], index=a420.index), axis=0)
        for strain, r in mu.iterrows():
            for col, v in r.items():
                t, _, w = str(col).partition(".")
                rows.append((strain, int(float(t)), int(w or 0), v))
    else:                                             # rows time, columns strain replicates
        b420, b550 = a420["Blank"].dropna().iloc[0], a550["Blank"].dropna().iloc[0]
        a420, a550 = a420.drop(columns="Blank") - b420, a550.drop(columns="Blank") - b550
        if "time_file" in s:                          # per-well reaction time, OD per condition
            tt = pd.read_csv(d / s["time_file"], index_col=0)[a420.columns]
            odc = pd.read_csv(d / s["od_cond_file"], index_col=0).iloc[0]
            odc.index = odc.index.str.replace("Wild type", "WT").str.strip()
            cond = [str(c).rsplit(" Rep ", 1)[0].strip() for c in a420.columns]
            rep = [int(str(c).rsplit(" Rep ", 1)[1]) - 1 for c in a420.columns]
            od = pd.Series([float(odc[c]) for c in cond], index=a420.columns)
            mu = 1000 * (a420 - 1.75 * a550) / (tt * V_ML) / od
            for col, c, k in zip(mu.columns, cond, rep):
                for t, v in mu[col].items():
                    rows.append((c, int(t), k, v))
        elif "od_file" in s:
            od = pd.read_csv(d / s["od_file"], index_col=0)
            mu = 1000 * (a420 - 1.75 * a550) / (s["t"] * V_ML * od)
            names = {i: k for k, cols in s["groups"].items() for i in cols}
            wells = {i: cols.index(i) for cols in s["groups"].values() for i in cols}
            for j, col in enumerate(mu.columns):
                for t, v in mu[col].items():
                    rows.append((names[j], int(t), wells[j], v))
        else:
            base = [str(c).split(".")[0].strip() for c in a420.columns]
            od = pd.Series([s["od"][b] for b in base], index=a420.columns)
            mu = 1000 * (a420 - 1.75 * a550).div(od, axis=1) / (s["t"] * V_ML)
            seen = {}
            for col, b in zip(mu.columns, base):
                w = seen[b] = seen.get(b, -1) + 1
                for t, v in mu[col].items():
                    rows.append((b, int(t), w, v))
    w = pd.DataFrame(rows, columns=["raw", "time_min", "well", "miller"])
    for e, st, t, k in DROP:
        if e == exp:
            hit = (w.raw == st) & (w.time_min == t) & (w.well == k)
            assert hit.sum() == 1, f"DROP {e} {st} {t}.{k} matched {hit.sum()} wells"
            w.loc[hit, "miller"] = np.nan
    w.insert(0, "exp", exp)
    return w


def wells():
    """Per-well Miller units for every raw plate."""
    w = pd.concat([_wells(e) for e in SPEC], ignore_index=True)
    w["strain"] = w.raw.str.lower().map(CANON).fillna(w.raw)
    return w


def _summ_raw(w):
    out = []
    for (exp, strain), g in w.groupby(["exp", "strain"], sort=False):
        t0, t1 = g.time_min.min(), g.time_min.max()
        m0 = g[g.time_min == t0].miller.mean()
        end = g[g.time_min == t1].miller.dropna()
        out.append((exp, strain, g.raw.iloc[0], "raw plate", t1, len(end), m0, end.mean(),
                    end.to_numpy() - m0))
    return out


def _summ_means():
    F = RAW / "2025-means" / "miller07172025andothers.xlsx"
    xl, out = pd.ExcelFile(F), []
    for sh, exp in MEANS.items():
        d = xl.parse(sh)
        d.columns = [str(c) for c in d.columns]
        if sh == "Sheet3":                            # transposed: strains are rows
            d = d.dropna(axis=1, how="all")
            tc = [c for c in d.columns if c != "Time"]
            times = [float(c) for c in tc]            # the times are the column headers
            for _, r in d.iloc[1:].iterrows():
                v = pd.to_numeric(r[tc], errors="coerce").to_numpy(float)
                raw = str(r["Time"]).strip()
                out.append((exp, CANON.get(raw.lower(), raw), raw, "means only",
                            int(times[-1]), np.nan, v[0], v[-1], None))
        else:
            body = d.iloc[1:]
            times = pd.to_numeric(body[d.columns[0]], errors="coerce").to_numpy()
            for s in d.columns[1:]:
                v = pd.to_numeric(body[s], errors="coerce").to_numpy(float)
                raw = s.strip()
                out.append((exp, CANON.get(raw.lower(), raw), raw, "means only",
                            int(times[-1]), np.nan, v[0], v[-1], None))
    return out


def load():
    """One row per strain per experiment: rise from t = 0 and % of the same-experiment WT rise."""
    t = pd.DataFrame(_summ_raw(wells()) + _summ_means(),
                     columns=["exp", "strain", "raw", "source", "end_min", "n_wells",
                              "miller_t0", "miller_end", "_ends"])
    t["rise"] = t.miller_end - t.miller_t0
    wt = t[t.strain == "WT"].set_index("exp").rise
    t["wt_rise"] = t.exp.map(wt)
    t["pct_wt"] = 100 * t.rise / t.wt_rise
    t["sd_wells_pct"] = [np.std(100 * e / w, ddof=1) if e is not None and len(e) > 1 else np.nan
                         for e, w in zip(t._ends, t.wt_rise)]
    return t.drop(columns="_ends").sort_values(["exp", "strain"]).reset_index(drop=True)


def check():
    """The raw 07-26 plate must reproduce the per-strain means in the workbook's Sheet2."""
    d = pd.ExcelFile(RAW / "2025-means" / "miller07172025andothers.xlsx").parse("Sheet2")
    d.columns = [str(c).strip() for c in d.columns]
    body = d.iloc[1:]
    w = wells()
    w = w[w.exp == "2025-07-26"].groupby(["raw", "time_min"]).miller.mean()
    worst = 0.0
    for s in d.columns[1:]:
        sheet = pd.to_numeric(body[s], errors="coerce").to_numpy(float)
        mine = w.loc[s].sort_index().to_numpy()
        worst = max(worst, float(np.nanmax(np.abs(sheet - mine))))
    assert worst < 1e-6, f"raw 07-26 plate disagrees with Sheet2 by {worst:.3g} MU"
    return worst


if __name__ == "__main__":
    print(f"cross-check: raw 2025-07-26 plate vs workbook Sheet2, max |diff| = {check():.1e} MU\n")
    t = load()
    t.to_csv(paths.intermediate("miller_summary.tsv"), sep="\t", index=False,
             float_format="%.3f")
    show = t.assign(pct_wt=t.pct_wt.round(1), sd_wells_pct=t.sd_wells_pct.round(1),
                    rise=t.rise.round(2), wt_rise=t.wt_rise.round(2))
    print(show[["exp", "strain", "source", "end_min", "n_wells", "rise", "wt_rise", "pct_wt",
                "sd_wells_pct"]].to_string(index=False))
