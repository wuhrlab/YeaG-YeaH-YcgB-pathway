"""Apparent half-lives per strain and replicate with the subcellular compartment of each protein (table of Fig. 3B-E;
also read by Figures 4 and 5).

LOCALISATION, the mapping all figures use:
    cytoplasm-facing, IM cytoplasm-facing        -> cytoplasm
    IM periplasm-facing, IM topology unknown     -> membrane
    exported                                     -> periplasm / exported
Note that **IM cytoplasm-facing counts as cytoplasm**: an inner-membrane protein whose bulk faces the
cytoplasm has cytoplasmic degradable mass. Proteins without a row in the localisation table are cytoplasm.

HALF-LIVES are the PER-REPLICATE fitted half-lives with an **8 h ceiling**, the convention of the earlier
survey (Gupta et al. 2024) and the one the substrate definitions use: half-lives at or beyond the fit ceiling are set
to it, a non-positive fit means no degradation and also goes to the ceiling, and nothing is corrected for run-to-run
differences in dilution rate. Strain columns are the means of the replicates.

Reads   data/processed/chemostat_half_lives/lab_total_halflives_by_rep_ceiling8.csv
        output/intermediate/ecoli_k12_localization_from_features.tsv   (code/annotation)
Writes  output/intermediate/fig3_halflives_by_strain.tsv, output/intermediate/fig3_halflives_summary.json
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

D6 = np.log(2) / 6.0
COMP = {"cytoplasm-facing": "cytoplasm", "IM cytoplasm-facing": "cytoplasm",
        "IM periplasm-facing": "membrane", "IM topology unknown": "membrane",
        "exported": "periplasm / exported"}
PANELS = [("B", "WT_1", "WT_2", "wild type, replicate 1", "wild type, replicate 2"),
          ("C", "WT", "dyeaG", "wild type", r"$\Delta yeaG$"),
          ("D", "WT", "yeaG-K116A", "wild type", "yeaG(K116A)"),
          ("E", "WT", "yeaG-K426A", "wild type", "yeaG(K426A)")]


def main():
    k = pd.read_csv(paths.data("chemostat_half_lives", "lab_total_halflives_by_rep_ceiling8.csv"), index_col=0)
    k.index.name = "g"; k = k.reset_index()
    k["gl"] = k.g.astype(str).str.lower().str.strip()
    loc = pd.read_csv(paths.need(paths.intermediate("ecoli_k12_localization_from_features.tsv")), sep="\t")
    loc["gl"] = loc.g.astype(str).str.lower().str.strip()
    d = k.merge(loc[["gl", "class"]], on="gl", how="left")
    d["compartment"] = d["class"].map(COMP)

    # THE RESIDUAL CLAUSE. The Methods define the cytoplasmic class as
    # EVERYTHING NOT OTHERWISE ASSIGNED, including proteins with no location annotation at all,
    # and the figure has to match that (165/317/124/115 proteins of the four panels, about
    # 13-15% of each panel).
    # Safe to fill blindly: all five `class` values in the localisation table are mapped by COMP
    # above, so a NaN here means no localisation row exists, never an unmapped class.
    d["compartment"] = d["compartment"].fillna("cytoplasm")

    # the table already holds fitted half-lives with the 8 h ceiling applied
    strains = {}
    for c in d.columns:
        if c in ("g", "gl", "class", "compartment"): continue
        v = pd.to_numeric(d[c], errors="coerce")
        if v.notna().sum() == 0: continue
        strains[c] = v
    hl = pd.DataFrame(strains); hl["gl"] = d["gl"]; hl["compartment"] = d["compartment"]
    for s in ("WT", "dyeaG", "dyeaH", "dycgB", "yeaG-K116A", "yeaG-K426A"):
        reps = [c for c in strains if c.rsplit("_", 1)[0] == s]
        if reps: hl[s] = hl[reps].mean(axis=1, skipna=True)

    hl.to_csv(paths.intermediate("fig3_halflives_by_strain.tsv"), sep="\t", index=False)
    print(f"{len(hl)} genes; compartment assigned for {hl.compartment.notna().sum()}")
    print(hl.compartment.value_counts().to_string())

    summary = {}
    print(f"\n{'panel':6s}{'x':14s}{'y':14s}{'n':>6}   per-compartment n (median x -> median y)")
    for lab, xs, ys, xl, yl in PANELS:
        sub = hl[[xs, ys, "compartment"]].dropna(subset=[xs, ys])
        rows = {}
        for c in ("cytoplasm", "membrane", "periplasm / exported"):
            s2 = sub[sub.compartment == c]
            if len(s2) == 0: continue
            rows[c] = dict(n=int(len(s2)), med_x=round(float(s2[xs].median()), 3),
                           med_y=round(float(s2[ys].median()), 3))
        summary[lab] = dict(x=xs, y=ys, xlabel=xl, ylabel=yl, n=int(len(sub)), by_compartment=rows)
        txt = "  ".join(f"{c.split(' ')[0][:4]} n={v['n']} {v['med_x']}->{v['med_y']}"
                        for c, v in rows.items())
        print(f"{lab:6s}{xs:14s}{ys:14s}{len(sub):>6}   {txt}")
    json.dump(summary, open(paths.intermediate("fig3_halflives_summary.json"), "w"), indent=1)
    print("\n-> fig3_halflives_by_strain.tsv, fig3_halflives_summary.json")


if __name__ == "__main__":
    main()
