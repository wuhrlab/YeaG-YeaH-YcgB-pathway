"""Numbers quoted in the text for the endogenous beta-galactosidase assay (Results, Fig. 2; Supplementary Methods).

  - induction in the yeaG deletion as per cent of the wild type of the same experiment, per experiment, and its median
    over the experiments (the experiment is the unit of replication)
  - number of experiments with wild type and the yeaG deletion, and how many of them include a control without IPTG
  - time of the last sample after induction, per experiment, and its range
  - the strains of the experiment drawn in Fig. 2B and 2C (2026-04-07)

The statistic is that of code/common/load_miller.py: rise = Miller units at the last sample minus Miller units at
induction; pct_wt = rise as a percentage of the wild-type rise of the same experiment.

Reads   data/processed/beta_galactosidase/ (through load_miller)
Writes  output/statistics/beta_galactosidase_summary.tsv and prints the numbers.
Usage:  python -I -B code/statistics_in_text/beta_galactosidase_summary.py
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
import load_miller

t = load_miller.load()
w = load_miller.wells()
MAIN = "2026-04-07"                                   # the experiment drawn in Fig. 2B and 2C

wt = t[t.strain == "WT"].set_index("exp")
ko = t[t.strain == "ΔyeaG"].set_index("exp")
assert wt.index.is_unique and ko.index.is_unique and sorted(wt.index) == sorted(ko.index) == sorted(t.exp.unique())
tab = pd.DataFrame({"source": wt.source, "last_sample_min": wt.end_min, "wells_per_point": wt.n_wells,
                    "wt_rise_miller": wt.rise, "dyeaG_rise_miller": ko.rise, "dyeaG_pct_of_wt": ko.pct_wt}).sort_index()
tab["time_points_raw_plate"] = w.groupby("exp").time_min.nunique().reindex(tab.index)
tab["control_without_IPTG"] = [bool(((t.exp == e) & (t.strain == "WT, no IPTG")).any()) for e in tab.index]
tab.round(3).to_csv(paths.statistic("beta_galactosidase_summary.tsv"), sep="\t")

pd.set_option("display.width", 250)
print("Experiments with wild type and the yeaG deletion (one row per experiment):")
print(tab.round(2).to_string())
print(f"\nnumber of experiments: {len(tab)}")
print(f"yeaG deletion, per cent of the wild-type rise: median {tab.dyeaG_pct_of_wt.median():.1f} % "
      f"(lowest {tab.dyeaG_pct_of_wt.min():.1f} %, highest {tab.dyeaG_pct_of_wt.max():.1f} %)")
print(f"last sample after induction: {int(tab.last_sample_min.min())} to {int(tab.last_sample_min.max())} min")
print(f"time points per raw plate (induction included): {int(tab.time_points_raw_plate.min())} to {int(tab.time_points_raw_plate.max())} "
      f"({int(tab.time_points_raw_plate.notna().sum())} experiments with a raw plate; the others are recorded as per-strain means)")
print(f"experiments with a control without IPTG: {int(tab.control_without_IPTG.sum())}")
m = t[t.exp == MAIN][["strain", "n_wells", "rise", "pct_wt", "sd_wells_pct"]]
print(f"\nExperiment {MAIN} (Fig. 2B, 2C): per cent of the wild-type rise, SD of the three technical replicates")
print(m.round(1).to_string(index=False))
