"""YeaG / YeaH / YcgB over the label-free time course, from the per-run CALIPER protein tables (Figure 7A, step 1).
The tables shipped in data/processed/caliper/quant/ hold the rows of the three module proteins and the columns read here.

Reads   data/processed/caliper/quant/<run>_quantified.parquet   for every run of data/processed/caliper/design.tsv
        (run, sample, hours); data/processed/annotation/UP000000625_83333.fasta (accession of each gene)
Writes  output/intermediate/module_timecourse.csv               one row per run of the design, in time order

Per protein (looked up by UniProt accession; the accession of each gene is read from the FASTA):
    <P>_uM, <P>_lo95_uM, <P>_hi95_uM   posterior median and 95 % credible interval, micromolar
                                       (= the pipeline's `bayesian`, `bay_2.5`, `bay_97.5`, which are mM, times 1,000)
    <P>_tier                           the pipeline's `est_tier`: point = a concentration; bound = not detected, upper
                                       bound only; absent = no row for this accession in the run's table
    <P>_upper_bound_uM                 for tier `bound`: 10 ** log_bound_mM * 1,000 (the pipeline's 95 % ceiling)
    <P>_n_det_pep                      detected peptide-charge rows booked to the protein
Stoichiometry (only where both proteins of the ratio are `point` estimates):
    YeaH_per_6_YeaG = 6 * YeaH / YeaG      YcgB_per_6_YeaG = 6 * YcgB / YeaG       (ratios of the posterior medians;
    no interval is given for a ratio here: the per-protein intervals are not independent and cannot simply be combined;
    code/statistics_in_text/module_copies_per_six_yeaG.py gives the intervals from the posterior draws)
`status`: ok | not quantified (no table for this run).

Usage:  python -I -B code/figure7/collect_module.py
        python -I -B code/figure7/collect_module.py --quant-dir DIR --design design.tsv --out out.csv [--fasta FASTA]
"""
import argparse
import math
import os
import re
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import paths
# protein label, gene symbol in the FASTA (GN=), expected UniProt accession (E. coli K-12)
MODULE = [("YeaG", "yeaG", "P0ACY3"), ("YeaH", "yeaH", "P76235"), ("YcgB", "ycgB", "P29013")]
NAN = float("nan")


def accessions_from_fasta(fasta):
    """{gene symbol: accession} for the three module genes, from UniProt headers (>sp|ACC|NAME ... GN=gene ...)."""
    want = {g for _, g, _ in MODULE}
    found = {}
    with open(fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            m = re.search(r"\bGN=(\S+)", line)
            if not m or m.group(1) not in want:
                continue
            parts = line[1:].split("|")
            if len(parts) < 3:
                continue
            found.setdefault(m.group(1), []).append(parts[1])
    for label, gene, expected in MODULE:
        hits = found.get(gene, [])
        if hits != [expected]:
            raise SystemExit("FASTA %s: gene %s -> %s, expected exactly [%s]" % (fasta, gene, hits, expected))
    return {gene: found[gene][0] for _, gene, _ in MODULE}


def run_tag(run):
    """File-name tag of a run, as the pipeline builds it (caliper.batch._tag)."""
    return re.sub(r"[^A-Za-z0-9]+", "_", str(run)).strip("_")


def _num(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return NAN
    return v


def protein_fields(table, acc):
    """Fields of one accession from a per-run protein table (a DataFrame), all concentrations in micromolar."""
    out = dict(uM=NAN, lo95_uM=NAN, hi95_uM=NAN, tier="absent", upper_bound_uM=NAN, n_det_pep=NAN)
    rows = table[table["Protein ID"].astype(str) == acc]
    if len(rows) == 0:
        return out
    if len(rows) > 1:
        raise SystemExit("accession %s occurs %d times in one protein table" % (acc, len(rows)))
    r = rows.iloc[0]
    conc = _num(r.get("bayesian"))
    tier = r.get("est_tier") if "est_tier" in table.columns else None
    if tier is None or (isinstance(tier, float) and math.isnan(tier)) or str(tier) == "":
        tier = "point" if math.isfinite(conc) else "bound"
    out["tier"] = str(tier)
    if math.isfinite(conc):
        out["uM"] = conc * 1e3
        out["lo95_uM"] = _num(r.get("bay_2.5")) * 1e3
        out["hi95_uM"] = _num(r.get("bay_97.5")) * 1e3
    lb = _num(r.get("log_bound_mM")) if "log_bound_mM" in table.columns else NAN
    if out["tier"] != "point" and math.isfinite(lb):
        out["upper_bound_uM"] = 10.0 ** lb * 1e3
    if "n_det_pep" in table.columns:
        out["n_det_pep"] = _num(r.get("n_det_pep"))
    return out


def per_six(partner, yeag):
    """Copies of a partner per six YeaG; NaN unless both are point estimates with positive concentrations."""
    if partner["tier"] != "point" or yeag["tier"] != "point":
        return NAN
    a, b = partner["uM"], yeag["uM"]
    if not (math.isfinite(a) and math.isfinite(b)) or b <= 0:
        return NAN
    return 6.0 * a / b


def collect(quant_dir, design_path, fasta, out_path):
    design = pd.read_csv(design_path, sep="\t", dtype={"run": str, "sample": str})
    for c in ("run", "sample", "hours"):
        if c not in design.columns:
            raise SystemExit("design file %s has no column %r" % (design_path, c))
    if design["run"].duplicated().any():
        raise SystemExit("duplicate run in %s" % design_path)
    design = design.sort_values("hours", kind="stable").reset_index(drop=True)
    acc = accessions_from_fasta(fasta)
    records = []
    for _, d in design.iterrows():
        rec = {"run": d["run"], "sample": d["sample"], "hours": d["hours"]}
        path = os.path.join(quant_dir, run_tag(d["run"]) + "_quantified.parquet")
        if not os.path.isfile(path):
            fields = {label: dict(uM=NAN, lo95_uM=NAN, hi95_uM=NAN, tier="", upper_bound_uM=NAN, n_det_pep=NAN)
                      for label, _, _ in MODULE}
            status = "not quantified"
        else:
            table = pd.read_parquet(path)
            for c in ("Protein ID", "bayesian", "bay_2.5", "bay_97.5"):
                if c not in table.columns:
                    raise SystemExit("%s has no column %r" % (path, c))
            fields = {label: protein_fields(table, acc[gene]) for label, gene, _ in MODULE}
            status = "ok"
        for label, _, _ in MODULE:
            f = fields[label]
            rec[label + "_uM"] = f["uM"]
            rec[label + "_lo95_uM"] = f["lo95_uM"]
            rec[label + "_hi95_uM"] = f["hi95_uM"]
            rec[label + "_tier"] = f["tier"]
            rec[label + "_upper_bound_uM"] = f["upper_bound_uM"]
            rec[label + "_n_det_pep"] = f["n_det_pep"]
        if status == "ok":
            rec["YeaH_per_6_YeaG"] = per_six(fields["YeaH"], fields["YeaG"])
            rec["YcgB_per_6_YeaG"] = per_six(fields["YcgB"], fields["YeaG"])
        else:
            rec["YeaH_per_6_YeaG"] = NAN
            rec["YcgB_per_6_YeaG"] = NAN
        rec["status"] = status
        records.append(rec)
    out = pd.DataFrame.from_records(records)
    out.to_csv(out_path, index=False)
    n_ok = int((out["status"] == "ok").sum())
    print("%s: %d runs in the design, %d quantified, %d not quantified yet" % (out_path, len(out), n_ok, len(out) - n_ok))
    for label, _, _ in MODULE:
        t = out.loc[out["status"] == "ok", label + "_tier"].value_counts().to_dict()
        print("  %s tiers: %s" % (label, t))
    both = out[["YeaH_per_6_YeaG", "YcgB_per_6_YeaG"]].notna().all(axis=1).sum()
    print("  runs with both stoichiometry ratios: %d" % int(both))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quant-dir", default=paths.data("caliper", "quant"))
    ap.add_argument("--design", default=paths.data("caliper", "design.tsv"))
    ap.add_argument("--fasta", default=paths.data("annotation", "UP000000625_83333.fasta"))
    ap.add_argument("--out", default=paths.intermediate("module_timecourse.csv"))
    a = ap.parse_args(argv)
    out = collect(a.quant_dir, a.design, a.fasta, a.out)
    return 0 if (out["status"] == "ok").any() else 1


if __name__ == "__main__":
    sys.exit(main())
