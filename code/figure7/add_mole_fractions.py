"""Mole and mass fractions of YeaG, YeaH and YcgB per run, added to the module table (Figure 7A, step 2).

Reads   output/intermediate/module_timecourse.csv (written by collect_module.py),
        data/processed/caliper/quant/<run>_quantified.parquet   per-run CALIPER values of the three module proteins
        data/processed/caliper/run_totals.tsv                    per run: sum_mM and n_point (see below)
Writes  output/intermediate/fig7_timecourse.csv: the module table with, per run,
    sum_mM, n_point                     sum of the posterior medians (`bayesian`, mM) over all proteins of the run, and the number of
                                        proteins with a point estimate (`est_tier` = point); both are read from run_totals.tsv,
                                        which holds these two numbers per run of the complete per-run CALIPER table
    <P>_molfrac, _molfrac_lo95, _molfrac_hi95   the pipeline's `mole_fraction`, `mole_fraction_2.5`, `mole_fraction_97.5`:
                                        fraction of all protein molecules, posterior median and 95 % credible interval
    <P>_massfrac                        the pipeline's `mass_fraction`
Nothing is computed here: the fractions are columns of the per-run tables.

Usage:  python -I -B code/figure7/add_mole_fractions.py
"""
import os, re, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

ACC = {"YeaG": "P0ACY3", "YeaH": "P76235", "YcgB": "P29013"}      # UniProt accessions, as in collect_module.py
t = pd.read_csv(paths.need(paths.intermediate("module_timecourse.csv")))
totals = pd.read_csv(paths.data("caliper", "run_totals.tsv"), sep="\t", float_precision="round_trip").set_index("run")
rows = []
for run in t["run"]:
    q = pd.read_parquet(paths.data("caliper", "quant", re.sub(r"[^A-Za-z0-9]+", "_", str(run)).strip("_") + "_quantified.parquet"))
    row = {"sum_mM": float(totals.loc[run, "sum_mM"]), "n_point": int(totals.loc[run, "n_point"])}      # sum over all proteins of the run and number of point estimates
    q = q.set_index("Protein ID")
    for label, acc in ACC.items():
        row[label + "_molfrac"] = q.loc[acc, "mole_fraction"]
        row[label + "_molfrac_lo95"] = q.loc[acc, "mole_fraction_2.5"]
        row[label + "_molfrac_hi95"] = q.loc[acc, "mole_fraction_97.5"]
        row[label + "_massfrac"] = q.loc[acc, "mass_fraction"]
    rows.append(row)
out = pd.concat([t, pd.DataFrame(rows)], axis=1)
out.to_csv(paths.intermediate("fig7_timecourse.csv"), index=False)
print("%s: %d runs, %d columns" % (paths.intermediate("fig7_timecourse.csv"), len(out), out.shape[1]))
