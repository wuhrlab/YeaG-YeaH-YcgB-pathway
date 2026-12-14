"""Beta-galactosidase assay of the knockouts assayed on one plate (three biological replicates per strain).

Same statistic as code/common/load_miller.py: rise = Miller units at the last time point (300 min) minus Miller units at
t = 0, as per cent of the wild-type rise of the same experiment; here per biological replicate (three per strain) against
the mean wild-type rise. There is no yeaG deletion on this plate. Six of these knockouts (asnB, hchA, yhbO, hybD, yieL,
clpB) are drawn in Figure 2C; plot_figure2.py recomputes their values and asserts them.

Reads   data/processed/beta_galactosidase/plate_screen_six_knockouts.csv
Writes  output/statistics/beta_galactosidase_plate_screen.tsv and prints the table.
Usage:  python -I -B code/statistics_in_text/beta_galactosidase_plate_screen.py
"""
import os, sys
import pandas as pd, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
d = pd.read_csv(paths.data("beta_galactosidase", "plate_screen_six_knockouts.csv"), float_precision="round_trip"); d.columns = [c.strip() for c in d.columns]
mu = "Miller Units (scatter corrected)"
assert d.shape == (180, 26) and d.Strain.nunique() == 10 and (d.groupby("Strain")["Replicate (biological)"].nunique() == 3).all()
# the Miller units of the sheet are reproduced from its own columns
r = 1000 * (d["Abs420 (corrected)"] - 1.75 * d["Abs550 (corrected)"]) / (d["Reaction time (min)"] * d["Volume (mL)"] * d["OD600 (dilution corrected)"])
assert (r - d[mu]).abs().max() < 1e-9
w = d.pivot_table(index=["Strain", "Replicate (biological)"], columns="Time (min)", values=mu)
rise = (w[300] - w[0]).unstack(); wt = rise.loc["WT"].mean()
out = pd.DataFrame({"miller_t0": w[0].groupby("Strain").mean(), "miller_300min": w[300].groupby("Strain").mean(), "rise": rise.mean(1), "rise_sd": rise.std(1),
                    "pct_wt": 100 * rise.mean(1) / wt, "pct_wt_lowest_replicate": 100 * rise.min(1) / wt, "pct_wt_highest_replicate": 100 * rise.max(1) / wt,
                    "mean_OD600": d.groupby("Strain")["OD600 (background corrected)"].mean()}).sort_values("pct_wt")
out.round(3).to_csv(paths.statistic("beta_galactosidase_plate_screen.tsv"), sep="\t")
print(f"wild-type rise {wt:.2f} Miller units (replicates {rise.loc['WT'].round(2).tolist()})"); print(out.round(1).to_string())
