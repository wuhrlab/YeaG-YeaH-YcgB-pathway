#!/usr/bin/env bash
# Runs every script of the repository in dependency order.
#
#   bash run_all.sh
#
# Prerequisites (see README.md):
#   - the Python environment of environment.yml (set PYTHON to its interpreter if `python` is another one);
#   - the published third-party tables under data/external/ (or YEAG_EXTERNAL_DATA pointing to them).
# Outputs go to output/figures, output/tables, output/statistics and output/intermediate; the text every script
# prints is kept in output/logs/<script>.log.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PYTHON=${PYTHON:-python}
LOGS=${YEAG_OUTPUT:-output}/logs
mkdir -p "$LOGS"

run () {
    local script=$1; shift
    echo "== $script"
    "$PYTHON" -I -B "$script" "$@" 2>&1 | tee "$LOGS/$(basename "${script%.py}").log"
}

# ---- annotation: subcellular location and the candidate set
run code/annotation/assign_localization.py
run code/annotation/candidate_set.py

# ---- Figure 1 and Supplementary Fig. S1 (time course)
run code/figure1/build_timecourse_matrix.py
run code/figure1/build_candidate_ranking.py
run code/figure1/plot_figure1.py
run code/supplementary_figures/plot_figure_S1.py
run code/statistics_in_text/timecourse_statistics.py

# ---- Figure 2 (beta-galactosidase assay)
run code/figure2/plot_figure2.py
run code/statistics_in_text/beta_galactosidase_summary.py
run code/statistics_in_text/beta_galactosidase_plate_screen.py

# ---- Figures 3 and 5 and Supplementary Fig. S3 (chemostat half-lives, substrate sets)
run code/figure5/build_gupta2024_halflife_table.py
run code/figure5/build_degradation_rates.py
run code/figure5/build_degradation_rates_run_dilution.py
run code/figure5/build_substrate_tests.py
run code/figure3/build_halflife_table.py
run code/figure3/plot_figure3.py
run code/figure5/build_survival.py
run code/figure5/build_halflife_panels.py
run code/figure5/build_substrate_sets.py
run code/figure5/build_set_fdr.py
run code/figure5/build_partition.py
run code/figure5/build_keyword_tests.py
run code/figure5/build_gupta2024_classes.py
run code/figure5/build_ftsh_batch.py
run code/figure5/plot_figure5.py
run code/supplementary_figures/plot_figure_S3.py
run code/statistics_in_text/chemostat_turnover_statistics.py

# ---- Figure 4 and Supplementary Fig. S2 (co-evolution, partners)
run code/supplementary_figures/knockout_module_levels.py
run code/figure4/build_coevolution_anchored.py
run code/figure4/normalize_coevolution.py
run code/figure4/classify_candidates.py
run code/figure4/plot_figure4.py
run code/supplementary_figures/plot_figure_S2.py
run code/statistics_in_text/coevolution_screen_statistics.py
run code/statistics_in_text/module_cooccurrence.py
run code/statistics_in_text/module_gene_neighbourhood.py
run code/statistics_in_text/module_phylum_breakdown.py

# ---- Figure 6 and Supplementary Fig. S4 (sdsR deletion), carbon run-out
run code/supplementary_figures/sdsr_substrate_test_and_figure_S4.py
run code/figure6/plot_figure6.py
run code/statistics_in_text/sdsr_median_shift_confidence_interval.py
run code/statistics_in_text/sdsr_module_protein_changes.py
run code/statistics_in_text/carbon_runout_manzanarez2026.py

# ---- Supplementary Fig. S5 (label-free knockout set)
run code/supplementary_figures/knockout_set_scores.py
run code/supplementary_figures/plot_figure_S5.py
run code/statistics_in_text/knockout_set_checks.py
run code/statistics_in_text/knockout_set_scores_by_condition.py

# ---- Figure 7 and Supplementary Fig. S7 (abundance of the module proteins, model; conservation of YcgB)
run code/figure7/collect_module.py
run code/figure7/add_mole_fractions.py
run code/figure7/plot_figure7.py
run code/supplementary_figures/plot_figure_S7.py
run code/statistics_in_text/module_copies_per_six_yeaG.py
run code/statistics_in_text/ycgB_metal_site.py
run code/statistics_in_text/midas_cofolding_screen.py

# ---- Supplementary Fig. S6 (size-exclusion chromatography)
run code/supplementary_figures/sec_loading_scale_and_apparent_mass.py
run code/supplementary_figures/plot_figure_S6.py
run code/statistics_in_text/sec_calibration_precision.py
run code/statistics_in_text/sec_coelution_yeaH_ycgB.py

# ---- Supplementary Tables S1 to S4 and Supplementary Dataset S1
run code/supplementary_tables/build_supplementary_tables.py
run code/supplementary_tables/build_dataset_S1.py
run code/supplementary_tables/assembly_check_deletions.py
run code/supplementary_tables/assembly_other_differences.py
run code/supplementary_tables/assembly_base_level_differences.py

# ---- optional: needs the ten AlphaFold 3 models of the YeaG dimer (data/LARGE_FILES.tsv)
if [ -d "${YEAG_LARGE_DATA:-data/large}/structure_models/yeaG_dimer_ATP_af3" ]; then
    run code/statistics_in_text/yeaG_dimer_site_distances.py
else
    echo "== skipped code/statistics_in_text/yeaG_dimer_site_distances.py (models not present, see data/LARGE_FILES.tsv)"
fi
# ---- co-evolution scoring, the method behind data/processed/coevolution/: needs the alignment store (data/LARGE_FILES.tsv)
if [ -d "${YEAG_LARGE_DATA:-data/large}/alignments" ]; then
    run code/coevolution_scoring/extract_msa_panel.py
    echo "== not started: code/coevolution_scoring/screen_proteome.py (the proteome-wide screen runs for hours on many cores; command in the README)"
else
    echo "== skipped code/coevolution_scoring/ (extract_msa_panel.py, screen_proteome.py): the alignment store is not present, see data/LARGE_FILES.tsv"
fi
echo "all scripts finished"
