"""Copies of YeaH and of YcgB per six YeaG with 95 % credible intervals, per run and for windows of the time course
(text: "0.9 copies of YeaH (95% credible interval 0.3 to 2.4) and 0.5 copies of YcgB (0.2 to 1.4) per six YeaG" from the
arrest of growth onward; "neither point estimate reaches two copies at any time").

Recipe (the convention of the CALIPER pipeline for the interval of a ratio):
  per run, d = log10 draws of the partner minus log10 draws of YeaG, draw by draw (concdraws_<...>.npz, 500 draws);
  centre = median(d); the reported interval of a protein is the posterior widened by a per-protein systematic term,
  sigma_final^2 = sigma_posterior^2 + sigma_sys^2 (log10), independent between proteins by the model's assumption, so for a
  ratio  sd^2 = var(d) + sigma_sys(partner)^2 + sigma_sys(YeaG)^2  and the interval is 10^(centre +- 1.96 sd), times 6.
  sigma_sys of a protein in a run = sqrt(s_final^2 - s_raw^2) with s = log10(hi/lo)/3.92 from bay_2.5/bay_97.5 and the *_raw columns.
  Over several runs the posterior parts average (independent between runs), the systematic terms do not: they are added once
  (root mean square over the runs of the window).

Reads   data/processed/caliper/design.tsv and quant/<run>_quantified.parquet (per-run tables, rows of the three module
        proteins), and the posterior
        draws of the three module proteins of each run, data/processed/caliper/posterior_draws_module_proteins/
        concdraws_<run>.npz (the three columns used here, taken from the full per-run file of draws of all proteins,
        which is listed in data/LARGE_FILES.tsv)
Writes  output/statistics/module_copies_per_six_yeaG.csv and prints the per-run table and the windows.

Usage:  python -I -B code/statistics_in_text/module_copies_per_six_yeaG.py
"""
import numpy as np, pandas as pd, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
Q = paths.data("caliper", "quant")
ACC = {"YeaG": "P0ACY3", "YeaH": "P76235", "YcgB": "P29013"}
des = pd.read_csv(paths.data("caliper", "design.tsv"), sep="\t")
rows = []
for r, hours in zip(des.run, des.hours):
    t = pd.read_parquet(f"{Q}/{r}_quantified.parquet").set_index("Protein ID")
    z = np.load(paths.data("caliper", "posterior_draws_module_proteins", f"concdraws_{r}.npz"), allow_pickle=True)
    ids = [str(x) for x in z["protein_ids"]]; D = z["draws"].astype(float)
    sys_, col = {}, {}
    for k, a in ACC.items():
        x = t.loc[a]
        s_fin = np.log10(x["bay_97.5"] / x["bay_2.5"]) / 3.92; s_raw = np.log10(x["bay_97.5_raw"] / x["bay_2.5_raw"]) / 3.92
        sys_[k] = float(np.sqrt(max(s_fin ** 2 - s_raw ** 2, 0.0))); col[k] = D[:, ids.index(a)]
        # the draws are the raw posterior: their spread must reproduce the *_raw interval
        assert abs(np.std(col[k]) - s_raw) < 0.25 * s_raw + 0.01, (r, k, np.std(col[k]), s_raw)
    row = {"run": r, "hours": hours}
    for k in ("YeaH", "YcgB"):
        d = col[k] - col["YeaG"]; c = float(np.median(d)); v = float(np.var(d, ddof=1))
        sd = np.sqrt(v + sys_[k] ** 2 + sys_["YeaG"] ** 2)
        row.update({f"{k}_per6": 6 * 10 ** c, f"{k}_per6_lo95": 6 * 10 ** (c - 1.96 * sd), f"{k}_per6_hi95": 6 * 10 ** (c + 1.96 * sd),
                    f"{k}_log10ratio": c, f"{k}_postvar": v, f"{k}_sys": sys_[k], f"{k}_per6_from_medians": 6 * t.loc[ACC[k], "bayesian"] / t.loc[ACC["YeaG"], "bayesian"]})
    row["YeaG_sys"] = sys_["YeaG"]; rows.append(row)
R = pd.DataFrame(rows); R.to_csv(paths.statistic("module_copies_per_six_yeaG.csv"), index=False)
print(R[["hours", "YeaH_per6", "YeaH_per6_lo95", "YeaH_per6_hi95", "YeaH_per6_from_medians", "YcgB_per6", "YcgB_per6_lo95", "YcgB_per6_hi95", "YcgB_per6_from_medians", "YeaG_sys", "YeaH_sys", "YcgB_sys"]].round(3).to_string(index=False))
print()
for lab, m in (("6.25 to 51 h", R.hours >= 6.25), ("7.5 to 12 h", (R.hours >= 7.5) & (R.hours <= 12)), ("15 to 51 h", R.hours >= 15), ("all 34", R.hours > 0)):
    w = R[m]; n = len(w); out = [f"{lab}: n = {n}"]
    for k in ("YeaH", "YcgB"):
        c = w[f"{k}_log10ratio"].mean(); post = w[f"{k}_postvar"].sum() / n ** 2
        s2 = (w[f"{k}_sys"] ** 2).mean() + (w["YeaG_sys"] ** 2).mean(); sd = np.sqrt(post + s2)
        out.append(f"{k} {6 * 10 ** c:.2f} (95 % CrI {6 * 10 ** (c - 1.96 * sd):.2f} to {6 * 10 ** (c + 1.96 * sd):.2f}; fold {10 ** (1.96 * sd):.2f}; median of runs {w[f'{k}_per6'].median():.2f})")
    print("; ".join(out))
print(f"\nhighest per-run point estimate over the {len(R)} runs: YeaH {R.YeaH_per6.max():.2f} (ratio of the posterior medians {R.YeaH_per6_from_medians.max():.2f}), "
      f"YcgB {R.YcgB_per6.max():.2f} ({R.YcgB_per6_from_medians.max():.2f}) copies per six YeaG")
