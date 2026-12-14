# Code for "A YeaG–YeaH–YcgB pathway degrades cytoplasmic proteins spared by canonical proteases in nitrogen-starved *Escherichia coli*"

This repository contains the analysis code and the processed input tables needed to reproduce the figures,
supplementary figures, supplementary tables and the statistics quoted in the text of the paper, starting from
processed tables (exported search results, fitted half-lives, per-run quantification tables, co-evolution scores,
structure-prediction summaries). Raw-file searches, structure prediction, alignment building and the absolute
quantification software are external steps; they are described below with their parameters.

## Layout

| Path | Content |
|---|---|
| `code/common/` | `paths.py` (every file location, relative to the repository root) and two data loaders used by several figures |
| `code/annotation/` | subcellular location and the candidate set, from the UniProt annotation |
| `code/figure1/` … `code/figure7/` | scripts of the main figures; a module there (`panels_figure1.py`, `panels_figure4.py`, `layout_figure5.py`, `panels_protease_knockouts.py`) is also used by the supplementary figure that belongs to the main figure |
| `code/supplementary_figures/` | scripts of Supplementary Figs S1 to S7 |
| `code/supplementary_tables/` | scripts of Supplementary Tables S1 to S4 and Supplementary Dataset S1 |
| `code/statistics_in_text/` | scripts that print the numbers quoted in the text |
| `code/coevolution_scoring/` | the co-evolution scoring method (needs the alignment store, which is not shipped; see "Co-evolution scoring scripts") |
| `data/processed/` | processed input tables shipped with the repository |
| `data/external/` | published third-party tables that the reader downloads (`EXTERNAL_FILES.tsv` lists them) |
| `data/LARGE_FILES.tsv` | large files that are not in the repository |
| `assets/` | rendered structure images and drawings that panels embed |
| `output/` | empty; the scripts write here |
| `run_all.sh` | every script in dependency order |
| `environment.yml` | the Python environment |

The names used here are those of the preprint. In the journal version, Supplementary Tables S1 to S4 are Datasets S1
to S4, Supplementary Dataset S1 (the genome assemblies) is Dataset S5, and Supplementary Figs S1 to S7 are
Figs. S1 to S7 of the SI Appendix.

## Setup and run

```
conda env create -f environment.yml
conda activate yeag_paper_code
# place the files listed in data/external/EXTERNAL_FILES.tsv under data/external/ (see "Data" below)
bash run_all.sh
```

`run_all.sh` runs every script with `python -I -B` (set `PYTHON=/path/to/python` to use another interpreter).
Each script can also be run on its own from any working directory, e.g.
`python -I -B code/figure1/plot_figure1.py`, once the scripts before it in `run_all.sh` have written their
intermediate tables. The scripts write

- figures to `output/figures/` (`Figure_1` … `Figure_7`, `Figure_S1` … `Figure_S7`, each as `.png` and `.pdf`),
- tables to `output/tables/` (`Table_S1_time_course.xlsx`, `Table_S2_half_lives.xlsx`, `Table_S3_coevolution.xlsx`,
  `Table_S4_substrate_classes.xlsx`, CSV copies of their sheets, `Dataset_S1_genome_assemblies/` and its `.zip`),
- small result tables to `output/statistics/`,
- tables passed from one script to the next to `output/intermediate/`,
- and `run_all.sh` keeps the text each script prints in `output/logs/<script>.log`. The scripts in
  `code/statistics_in_text/` print the quoted numbers.

Three environment variables move a location without editing a script: `YEAG_EXTERNAL_DATA` (in place of
`data/external/`), `YEAG_LARGE_DATA` (in place of `data/large/`) and `YEAG_OUTPUT` (in place of `output/`).

The figures were made with the package versions of `environment.yml`; the PNG files depend on the versions of
matplotlib and of its font rendering. Fixed random seeds are set in the scripts (k-means: seed 20260921, 50
initializations; resampling and matched sets: seeds given in the scripts).

## Display items, scripts, inputs and outputs

Scripts are listed in the order in which they run; `output/intermediate/` tables are named with the script that
writes them. "external" marks files of `data/external/`.

| Display item | Scripts (in run order) | Inputs | Output |
|---|---|---|---|
| **Fig. 1** A–C | `code/annotation/assign_localization.py`, `code/annotation/candidate_set.py`, `code/figure1/build_timecourse_matrix.py`, `code/figure1/build_candidate_ranking.py`, `code/figure1/plot_figure1.py` (with `panels_figure1.py` and `panel_a.py`) | `data/processed/timecourse_tmt/` (three peptide tables, read through `code/common/load_prefrac.py`); `data/processed/annotation/uniprot_ecoli_k12_reviewed_features.tsv`, `Pfam-A.clans.tsv`; external `regulondb/`; `assets/figure1/workflow_strip.png` | `output/figures/Figure_1` |
| **Fig. 2** A–D | `code/figure2/plot_figure2.py` (with `assay_schematic.py`) | `data/processed/beta_galactosidase/` (plate readings of eight experiments, read through `code/common/load_miller.py`, and `plate_screen_six_knockouts.csv`); `output/intermediate/candidates_ranked.csv` (Fig. 1 chain); `assets/figure2/` | `output/figures/Figure_2` |
| **Fig. 3** A–E | `code/figure3/build_halflife_table.py`, `code/figure3/plot_figure3.py` | `data/processed/chemostat_half_lives/lab_total_halflives_by_rep_ceiling8.csv`; `output/intermediate/ecoli_k12_localization_from_features.tsv` (annotation) | `output/figures/Figure_3` |
| **Fig. 4** A–F | `code/figure4/build_coevolution_anchored.py`, `normalize_coevolution.py`, `classify_candidates.py`, `plot_figure4.py` (with `panels_figure4.py`) | `data/processed/coevolution/proteome_screen.tsv`; `data/processed/timecourse_tmt/`; `data/processed/beta_galactosidase/`; `data/processed/annotation/uniprot_ecoli_k12_reviewed_features.tsv`; intermediates of the Fig. 1 and Fig. 3 chains; `assets/figure4/` | `output/figures/Figure_4` |
| **Fig. 5** A–H | `code/figure5/build_gupta2024_halflife_table.py`, `build_degradation_rates.py`, `build_degradation_rates_run_dilution.py`, `build_substrate_tests.py`, (`code/figure3/build_halflife_table.py`), `build_survival.py`, `build_halflife_panels.py`, `build_substrate_sets.py`, `build_set_fdr.py`, `build_partition.py`, `build_ftsh_batch.py` (panel D), `plot_figure5.py` (with `layout_figure5.py`) | `data/processed/chemostat_half_lives/per_run/` (11 runs); `data/processed/batch_starvation/ftsh_batch_protein_signal.tsv` (panel D); external `gupta2024/MOESM4.xlsx`, `MOESM5.xlsx`, `MOESM9.xlsx`; `data/processed/annotation/UP000000625_83333.fasta`, `uniprot_keywords_by_gene.csv`; `data/processed/structure/fig5_structure.tsv`; localization table (annotation) | `output/figures/Figure_5` |
| **Fig. 6** A–C | `code/supplementary_figures/sdsr_substrate_test_and_figure_S4.py`, `code/figure6/plot_figure6.py` | external `mcquail2024/` (four files), `manzanarez2026/sd03.xlsx`; `output/intermediate/fig5_sets.tsv` (Fig. 5 chain) | `output/figures/Figure_6` |
| **Fig. 7** A–D | `code/figure7/collect_module.py`, `add_mole_fractions.py`, `plot_figure7.py` (with `model_panels.py`) | `data/processed/caliper/design.tsv`, `quant/` (per-run values of the three module proteins, 34 runs), `run_totals.tsv`; `data/processed/annotation/UP000000625_83333.fasta`; `assets/figure7/` | `output/figures/Figure_7` |
| **Supplementary Fig. S1** A–E | the scripts of the Fig. 1 chain up to `code/figure1/build_candidate_ranking.py`, then `code/supplementary_figures/plot_figure_S1.py` (with `code/figure1/panels_figure1.py`) | as Fig. 1, without the workflow drawing | `output/figures/Figure_S1` |
| **Supplementary Fig. S2** A–D | `code/supplementary_figures/knockout_module_levels.py`, `code/figure4/build_coevolution_anchored.py`, `normalize_coevolution.py`, `code/supplementary_figures/plot_figure_S2.py` (with `code/figure4/panels_figure4.py`) | `data/processed/coevolution/proteome_screen.tsv`, `msa_panel.json`; `data/processed/knockout_dia/` | `output/figures/Figure_S2` |
| **Supplementary Fig. S3** A–C | the scripts of the Fig. 5 chain up to `code/figure5/build_substrate_sets.py` (with `build_degradation_rates_run_dilution.py` for panel B), then `code/figure5/build_keyword_tests.py`, `build_gupta2024_classes.py`, `code/supplementary_figures/plot_figure_S3.py` (with `code/figure5/layout_figure5.py` and `panels_protease_knockouts.py`) | as Fig. 5 (`uniprot_keywords_by_gene.csv` for panel A, external `gupta2024/MOESM5.xlsx` for the classes of panel C) | `output/figures/Figure_S3` |
| **Supplementary Fig. S4** | `code/supplementary_figures/sdsr_substrate_test_and_figure_S4.py` | as Fig. 6 | `output/figures/Figure_S4` |
| **Supplementary Fig. S5** | `code/supplementary_figures/knockout_set_scores.py`, `plot_figure_S5.py` | `data/processed/knockout_dia/`; `output/intermediate/fig5_sets.tsv` | `output/figures/Figure_S5` |
| **Supplementary Fig. S6** | `code/supplementary_figures/sec_loading_scale_and_apparent_mass.py`, `plot_figure_S6.py` (with `sec_panels.py`) | `data/processed/sec/` (two per-fraction tables); `data/processed/annotation/ecoli_k12_MG1655_UP000000625.fasta` | `output/figures/Figure_S6`, `output/tables/Figure_S6_data.csv` |
| **Supplementary Fig. S7** | `code/supplementary_figures/plot_figure_S7.py` | `data/processed/structure/fig7_ycgB_conservation.tsv` | `output/figures/Figure_S7` |
| **Supplementary Tables S1–S4** | `code/supplementary_tables/build_supplementary_tables.py` (after all figure scripts) | intermediates of the figure chains; `data/processed/chemostat_half_lives/lab_total_halflives_by_rep_ceiling8.csv`; `data/processed/knockout_dia/`; `data/processed/structure/sub_yeaH_full_scores.tsv`; `data/processed/annotation/UP000000625_83333.fasta`; external `mcquail2024/Supplementary Data 4.xlsx` | `output/tables/Table_S1` … `Table_S4` (`.xlsx`) and `csv/` |
| **Supplementary Dataset S1** | `code/supplementary_tables/build_dataset_S1.py`; checks behind its table of differences: `assembly_check_deletions.py`, `assembly_other_differences.py`, `assembly_base_level_differences.py` | `data/processed/genome_assemblies/` (assembly, annotation and sequencing summary of the two strains) | `output/tables/Dataset_S1_genome_assemblies/` and `.zip` |

### Statistics quoted in the text

| Topic | Script (`code/statistics_in_text/`) | Inputs |
|---|---|---|
| Time course, induction template, candidates, clusters and regulons (Fig. 1, Supplementary Fig. S1) | `timecourse_statistics.py` (and the printed output of `code/figure1/build_candidate_ranking.py`) | intermediates of the Fig. 1 chain |
| β-galactosidase induction over the experiments; the knockouts assayed on one plate | `beta_galactosidase_summary.py`, `beta_galactosidase_plate_screen.py` | `data/processed/beta_galactosidase/` |
| Distances at the nucleotide site of the YeaG dimer model | `yeaG_dimer_site_distances.py` (optional) | the ten AlphaFold 3 models (`data/LARGE_FILES.tsv`); the values of the top-ranked model are in `assets/figure2/yeaG_dimer_render.json` |
| Chemostat half-lives, substrate sets and their false-discovery rates, survival, partition, mass flux, disorder, keywords, protease-knockout runs, carbon- and phosphate-limited chemostats | `chemostat_turnover_statistics.py` | intermediates of the Fig. 3 and Fig. 5 chains; external `gupta2024/MOESM4.xlsx` |
| Batch starvation of Δ*ftsH* and its parent (Fig. 5D): medians of the sets and tests | `code/figure5/build_ftsh_batch.py` (writes `output/statistics/figure5_ftsh_batch.txt`) | `data/processed/batch_starvation/`; `output/intermediate/fig5_sets.tsv` |
| Co-evolution screen, reciprocity, annotated peptidases, heterodimer confidence | `coevolution_screen_statistics.py` | intermediates of the Fig. 4 chain; `data/processed/coevolution/msa_panel.json`; `data/processed/structure/ycgB_yeaH_af3_model_confidences.tsv` |
| Co-occurrence, gene neighborhood and phyla of the three families | `module_cooccurrence.py`, `module_gene_neighbourhood.py`, `module_phylum_breakdown.py` | `data/processed/coevolution/uniprot_pfam/` |
| Levels of the module proteins in the deletion strains (Welch tests) | `code/supplementary_figures/knockout_set_scores.py` (writes `output/statistics/module_levels_welch.csv`) | `data/processed/knockout_dia/` |
| *sdsR* deletion: median change with confidence interval, module proteins | `sdsr_median_shift_confidence_interval.py`, `sdsr_module_protein_changes.py` | `output/intermediate/sdsR_limma_with_fig5_sets.tsv` |
| Carbon run-out of Manzanarez *et al* (2026) | `carbon_runout_manzanarez2026.py` | external `manzanarez2026/sd03.xlsx`; `output/intermediate/fig5_sets.tsv` |
| Knockout set: shifts, tests, matched sets, carbon against nitrogen starvation | `knockout_set_checks.py`, `knockout_set_scores_by_condition.py` | `data/processed/knockout_dia/`; outputs of `knockout_set_scores.py` |
| Copies of YeaH and YcgB per six YeaG with credible intervals | `module_copies_per_six_yeaG.py` | `data/processed/caliper/` (per-run values and `posterior_draws_module_proteins/`) |
| Size-exclusion calibration and apparent masses; co-elution of YeaH and YcgB | `sec_calibration_precision.py`, `sec_coelution_yeaH_ycgB.py` | outputs of `sec_loading_scale_and_apparent_mass.py` |
| Metal site of YcgB: coordination in the models (numbers in the text), conservation (Supplementary Fig. S7) | `ycgB_metal_site.py` | `data/processed/structure/metal_site_distances.csv`, `fig7_ycgB_conservation.tsv` |
| MIDAS co-folding screen | `midas_cofolding_screen.py` | `data/processed/structure/sub_yeaH_full_scores.tsv`; `output/intermediate/fig5_sets.tsv` |

Not computed in this repository (values measured in PyMOL or with Foldseek, see "External steps"): the superposition
of the two metal sites, the comparison of the AlphaFold 3 and Boltz-2 models of the heterodimer, the ranking of the
alignment columns of YeaH by entropy, and the structural search with the YeaH model.

## Co-evolution scoring scripts (`code/coevolution_scoring/`)

These three scripts are the method behind the two shipped tables of `data/processed/coevolution/`. They read the
alignment store (about 37 GB, one alignment file per protein; `data/LARGE_FILES.tsv`), which is not in the
repository: place it under `data/large/alignments/` or set `YEAG_LARGE_DATA`. The figure scripts do not call them;
they read the shipped tables.

| Script | What it does | Relation to the shipped table |
|---|---|---|
| `dca.py` | functions: reading an alignment, pairing two alignments by organism, sequence weights, mutual information between columns with the average product correction | imported by the two scripts below |
| `screen_proteome.py` | scores every protein of the store against YeaG, YeaH, YcgB and 24 reference anchors (fixed seed) | `data/processed/coevolution/proteome_screen.tsv` is the concatenation of the 24 shard outputs of `python -I -B code/coevolution_scoring/screen_proteome.py --n-ref 24 --nproc 32 --shard <i>/24` (3,680 proteins); the shipped table carries eight further columns (`pathway_ns`, `z_ns`, `excess_ns`, `ratio_ns`, `ld`, `base`, `scale`, `excess_dc`) that no script reads. Not run by `run_all.sh` (hours on many cores); it writes to `output/intermediate/` |
| `extract_msa_panel.py` | species-paired alignment excerpt of YeaG and YcgB around the column pair with the highest mutual information (Supplementary Fig. S2A) | writes `output/intermediate/msa_panel.json`, the file shipped as `data/processed/coevolution/msa_panel.json`. Run by `run_all.sh` only when the alignment store is present (otherwise skipped with a message) |

## Panels that are drawings or structure renders

| Panel | What is shipped |
|---|---|
| Fig. 1A, workflow | drawing created in BioRender (credit in the paper), shipped as an image (`assets/figure1/workflow_strip.png`); the growth curve beside it is drawn from the OD600 readings written in `code/figure1/panel_a.py` |
| Fig. 2A | drawn by `code/figure2/assay_schematic.py`; the skeletal formulae use 2D coordinates laid out with RDKit from the PubChem SMILES of ONPG, β-D-galactose and *o*-nitrophenol (`assets/figure2/onpg_structures.json`) |
| Fig. 2D | domain bar drawn by the script; the two pictures are PyMOL renders of the top-ranked AlphaFold 3 model of the YeaG dimer with ATP, shipped as images with their marker images and render record (`assets/figure2/`) |
| Fig. 3A, Fig. 4A, Fig. 6A, Fig. 7D | drawn by the figure scripts (matplotlib); no data |
| Fig. 4F | PyMOL render of the AlphaFold 3 model of the YcgB–YeaH heterodimer, shipped as an image (`assets/figure4/`) |
| Fig. 7B | PyMOL renders of the TpkB hexamer (PDB 9XIQ), NorQ₆:NorD₁ (PDB 9QHD) and the predicted YeaG₆:YeaH₁:YcgB₁, superimposed through the AAA+ ring and drawn from one viewpoint (AAA+ rings gold, vWA partner blue, YcgB red, the residues of the MIDAS and of the metal site green), shipped as images with their render records (`assets/figure7/`) |
| Fig. 7C | PyMOL render of the modeled metal site of *E. coli* YcgB superimposed on that of *T. thermophilus* Q5SK11, shipped as an image (`assets/figure7/`); how often each residue coordinates the ion in the models (numbers in the text) is recomputed by `code/statistics_in_text/ycgB_metal_site.py` |

## Data

### Mass-spectrometry data

ProteomeXchange/PRIDE accession: PXD088995.

The files listed in `data/LARGE_FILES.tsv` (full peptide-level exports of the time course, DIA-NN reports, posterior
draws of all proteins, alignments, predicted models) are not in the repository; the tables reduced from them are in
`data/processed/`. No script of `run_all.sh` needs them, except the optional `yeaG_dimer_site_distances.py`; the
scripts of `code/coevolution_scoring/` need the alignment store.

### Processed input tables (`data/processed/`)

| Folder | Content |
|---|---|
| `timecourse_tmt/` | peptide-level tables of the three TMTpro 18-plex replicates of the time course (gene symbol, parsimony flag, summed and per-channel reporter signal-to-noise) |
| `beta_galactosidase/` | plate readings (A420, A550, OD600, reaction times) of the β-galactosidase experiments, for the strains reported in the paper |
| `chemostat_half_lives/` | fitted apparent half-lives: one table per chemostat run (`per_run/`) and the per-replicate table with the 8 h ceiling |
| `batch_starvation/` | protein signal in the six samples of four batch nitrogen-starvation proteomes of Gupta *et al* (2024; PRIDE PXD042444): Δ*ftsH* and its parent strain, two experiments each (Fig. 5D) |
| `knockout_dia/` | label-free knockout set: run design, gene-level MaxLFQ matrix (log₂), precursors at 1% q-value |
| `coevolution/` | co-evolution scores of every protein against YeaG, YeaH, YcgB and 24 anchor proteins; the example alignment of Supplementary Fig. S2A; UniProtKB entries of the Pfam families PF06798, PF04285, PF04293 and PF06240 (retrieved 13 October 2026) |
| `caliper/` | CALIPER output for YeaG, YeaH and YcgB in the 34 label-free runs of the time course: per-run values (`quant/`, three rows per run), posterior draws (`posterior_draws_module_proteins/`), two totals per run over all proteins (`run_totals.tsv`: sum of the posterior medians, number of point estimates) and the run design |
| `sec/` | protein quantity per size-exclusion fraction, without added nucleotide and with ATPγS |
| `structure/` | per-protein pLDDT summary of the AlphaFold Database models; per-column identity of YcgB; ion–ligand distances of the YcgB site in the predicted models; confidence of the fifteen heterodimer models; scores of the MIDAS co-folding screen |
| `annotation/` | UniProt annotation export of *E. coli* K-12 (18 September 2026), UniProt keywords by gene, UniProt reference proteome UP000000625 (FASTA; three downloads that differ in a few gene names: `UP000000625_83333.fasta` for the turnover and abundance scripts, `ecoli_k12_MG1655_UP000000625.fasta` for the size-exclusion script, `uniprot_ecoli_k12_reviewed.fasta` for the co-evolution screen), Pfam clan table |
| `genome_assemblies/` | long-read assemblies, annotation and sequencing summaries of NCM3722 and of NCM3722 Δ*clpP* Δ*lon*::kan Δ*hslV* |

Sources of the annotation tables: UniProt (UniProt Consortium, 2025), Pfam (Mistry *et al*, 2021).

### External published data (`data/external/`)

These tables are not redistributed. Download them and place them under the paths given in
`data/external/EXTERNAL_FILES.tsv`, which lists the md5 checksum of the copy that was used.

| Path under `data/external/` | Source | md5 |
|---|---|---|
| `gupta2024/MOESM4.xlsx` | Gupta *et al* (2024) *Nat Commun* 15: 5890, Supplementary Table S1 (half-lives) | `755b3c5dfea30f6d6cc56eaf5f0f8a5e` |
| `gupta2024/MOESM5.xlsx` | same article, Supplementary Table S2 (protease classes) | `45fca2b3e03af3b15289792feeec17ab` |
| `gupta2024/MOESM9.xlsx` | same article, Supplementary Table S6 (cellular concentrations) | `947c886ca77de4f498c0c2a0642458ff` |
| `mcquail2024/Supplementary Data 4.xlsx` | McQuail *et al* (2024) *Nucleic Acids Res* 52: 2323–2339, Supplementary Data 4 (protein, limma) | `22c87c67bc53fab97060e31bfb697c1c` |
| `mcquail2024/Supplementary Data 5.xlsx` | same article, Supplementary Data 5 (mRNA, DESeq2) | `4e4841d35b81a192556e00f5c85da432` |
| `mcquail2024/P2514_fractionated_protein.tsv` | ProteomeXchange/PRIDE PXD045656, protein table | `a8838557f741e8fdb9c90447f1ee9ba8` |
| `mcquail2024/metadata.csv` | ProteomeXchange/PRIDE PXD045656, channel annotation | `9aca558a579e7019506926e276a233f6` |
| `manzanarez2026/sd03.xlsx` | Manzanarez *et al* (2026) *Proc Natl Acad Sci USA* 123: e2611560123, Dataset S3 | `9d3f0367329ba33aff3a90a27c749033` |
| `regulondb/NetworkSigmaGene.tsv` | RegulonDB release 13.5, data set NetworkSigmaGene | `1743ba0e914eddb6cabfcc2ad3331772` |
| `regulondb/NetworkRegulatorGene.tsv` | RegulonDB release 13.5, data set NetworkRegulatorGene | `50559db483048ceb035f7768adc281bb` |

Which scripts need which external tables: the time-course matrix (`code/figure1/build_timecourse_matrix.py`, on
which Figs 1, 2 and 4 and Supplementary Fig. S1 depend) reads the RegulonDB tables; the substrate sets (Fig. 5 and
everything that reads `output/intermediate/fig5_sets.tsv`: Fig. 6, Supplementary Figs S3, S4 and S5, the
supplementary tables) need the tables of Gupta *et al* (2024); Fig. 6 and Supplementary Fig. S4 need in addition the
files of McQuail *et al* (2024) and of Manzanarez *et al* (2026). Figs 3 and 7 and Supplementary Figs S2, S6 and S7
need no external table.

## External steps (not part of this repository)

The scripts start from processed tables. The steps that produced those tables were run with other software and are
described here with the parameters stated in the Methods and Supplementary Methods of the paper.

### Database searches of the isobaric-label experiments (time course, chemostats)

- Software: SEQUEST (Eng *et al*, 1994) through the Gygi Lab GFY pipeline, as in Gupta *et al* (2024).
- Database: UniProt *E. coli* K-12 proteome with common contaminants and reversed decoys.
- Parameters: precursor tolerance 20 ppm; Lys-C and trypsin specificity at both peptide ends; N-ethylmaleimide on
  cysteine as a fixed modification; 1% false-discovery rate at the peptide level by linear discriminant analysis,
  then at the protein level.
- Acquisition: time course, one TMTpro 18-plex per culture, 24 high-pH reversed-phase fractions, Orbitrap Ascend,
  synchronous-precursor-selection MS3 with real-time search (MS1 at 120,000 resolution, CID MS2 in the ion trap,
  HCD MS3 of five fragment ions at 45,000 resolution); chemostats, TMTpro with complementary-ion quantification
  (TMTproC), MS2 in the Orbitrap at 45,000 resolution.
- Output used here: the peptide-level export of each time-course replicate (`data/processed/timecourse_tmt/`, the
  columns that the loader reads). Protein abundances are calculated by the scripts from peptide-spectrum matches
  unique to one protein with a summed signal-to-noise of at least 100.

### Half-life fitting (chemostats)

- Apparent half-lives were fitted to the decay of the ¹⁴N monoisotopic peak with the pipeline of the earlier survey
  (Gupta *et al*, 2024). Half-lives of 8 h or more, and fits without detectable decay, were set to 8 h.
- Output used here: one table of fitted half-lives per chemostat run (`data/processed/chemostat_half_lives/`).

### Batch starvation of Δ*ftsH* (Fig. 5D)

- Data: four multiplexed proteomes (TMTproC) of the earlier survey (Gupta *et al*, 2024; PRIDE PXD042444, runs
  TGR_13458, TGR_13460, TGR_13630 and TGR_13634): Δ*ftsH* and its parent strain, each sampled six times after transfer
  to nitrogen-free medium, in two experiments. Processing as in that study (Johnson *et al*, 2021).
- Output used here: the signal of each protein in the six samples of each run, summed over its peptide-spectrum
  matches, with their number (`data/processed/batch_starvation/ftsh_batch_protein_signal.tsv`).
- The values drawn in the panel are the sheet `batch_starvation_ftsH` of Supplementary Table S4.

### Searches of the data-independent acquisitions (knockout set, size-exclusion fractions, label-free time course)

- Software: DIA-NN, versions 2.2.0 to 2.7.0 (Demichev *et al*, 2020).
- Library: predicted from the UniProt reference proteome of *E. coli* K-12 MG1655 (UP000000625); tryptic peptides of
  7 to 30 residues with at most one missed cleavage; N-ethylmaleimide on cysteine as a fixed and methionine oxidation
  as a variable modification.
- Settings: match-between-runs; 1% q-value for precursors and protein groups.
- Size-exclusion fractions: a protein was assigned a quantity only if at least three of its precursors passed these
  filters in that fraction. Knockout set: protein quantities are DIA-NN's gene-level MaxLFQ values from unique
  peptides.
- Acquisition: Orbitrap Astral (MS1 at 240,000 resolution; MS2 in 2 m/z windows over m/z 380–980; 33- or 70-min
  methods) for the size-exclusion fractions and the label-free time course; Orbitrap Eclipse (MS1 at 120,000
  resolution; 75 MS2 windows of 8 m/z over m/z 350–950 at 15,000 resolution; 70-min method) for the knockout set.
- Output used here: precursor, gene-level and per-fraction quantity tables reduced from the DIA-NN reports
  (`data/processed/knockout_dia/`, `data/processed/sec/`).

### Abundance of the module proteins (Fig. 7A)

- Software: CALIPER (Pujari *et al*, 2026). The 34 samples of one culture of the time course (3 to 51 h) were
  measured label-free, one injection each, and each run was searched on its own. CALIPER infers the abundances of
  all proteins of a run in one hierarchical Bayesian model from detected and missing peptides, with peptide response
  factors predicted from sequence, and reports posterior medians with 95% credible intervals.
- Output used here: the per-run values and the posterior draws of the three module proteins, and two totals per
  run over all proteins (`data/processed/caliper/`). The complete per-run tables are not in the repository
  (`data/LARGE_FILES.tsv`).

### Alignments and co-evolution scores (Fig. 4A,B, Supplementary Fig. S2A–C, Supplementary Table S3)

- Alignments: species-annotated alignments of the reviewed UniProt *E. coli* K-12 proteome, built with the
  MMseqs2-GPU pipeline of AlphaFast (Steinegger & Söding, 2017; Kallenborn *et al*, 2025; Perry *et al*, 2026). One
  sequence per taxon; two alignments paired on the taxa present in both; proteins sharing fewer than 250 taxa with
  YeaG, YeaH or YcgB not scored; at most 2,000 shared taxa, drawn at random.
- Score: sequences weighted by the inverse of the number of sequences within 80% identity; mutual information
  between columns of the two proteins with the average product correction (Dunn *et al*, 2008); raw score = mean of
  the 50 strongest inter-protein column pairs, computed against YeaG, YeaH, YcgB and 24 anchor proteins drawn at
  random from the deepest quarter of alignments. The scoring code is in `code/coevolution_scoring/` (see
  "Co-evolution scoring scripts" below); it was run on the alignment store, which is not shipped.
- Output used here: the table of raw scores per protein (`data/processed/coevolution/proteome_screen.tsv`) and the
  example alignment of Supplementary Fig. S2A (`msa_panel.json`). The subtraction of the anchor mean and the
  normalization to the 300 proteins nearest in alignment depth and length are done by the scripts of `code/figure4/`.
- Per-column identity of YcgB (Supplementary Fig. S7): fraction of rows carrying the *E. coli* residue among the rows with a
  residue at that position, over the two alignments of YcgB taken together
  (`data/processed/structure/fig7_ycgB_conservation.tsv`). The columns of YeaH were ranked by Shannon entropy in its
  alignment.
- Co-occurrence: all UniProtKB entries carrying the Pfam family of YeaG (PF06798), YeaH (PF04285) or YcgB (PF04293)
  were retrieved on 13 October 2026, with CoxG (PF06240) as the comparator family
  (`data/processed/coevolution/uniprot_pfam/`).

### Structure prediction and structure analysis (Figs 2D, 4F, 7B,C)

- AlphaFold 3 (Abramson *et al*, 2024) run through AlphaFast (Perry *et al*, 2026), three seeds by five diffusion
  samples (fifteen models) unless stated otherwise; Boltz-2 version 2.1.1 (Passaro *et al*, 2025) and Chai-1
  (chai_lab 0.6.1; Chai Discovery *et al*, 2024), five models each. Alignments from the pipeline of the co-evolution
  screen or, for the YeaG dimer and the YcgB–YeaH heterodimer, those returned by the AlphaFold Server.
- YeaG dimer (Fig. 2D): two ATP and two Mg²⁺, ten models; distances are the smallest distances between non-hydrogen
  atoms in the top-ranked model.
- YcgB–YeaH heterodimer (Fig. 4F): fifteen models without ligands, scored by the median interface predicted
  TM-score and the median of the smallest predicted aligned error between the two chains
  (`data/processed/structure/ycgB_yeaH_af3_model_confidences.tsv`). The AlphaFold 3 and Boltz-2 models were compared
  after superposition on YcgB (PyMOL) as the displacement of the Cα atoms of YeaH; interface residues of YeaH are
  those with a Cα atom within 8 Å of a Cα atom of YcgB.
- Assembly (Fig. 7B): six YeaG, one YeaH and one YcgB with six ATP, six Mg²⁺, one Zn²⁺ and one Mn²⁺; superimposed on
  NorQ₆:NorD₁ (PDB 9QHD) and on the TpkB hexamer (PDB 9XIQ) through the AAA+ ring, by structural alignment of one
  subunit (PyMOL, cealign) followed by alignment of the ring centers and axes.
- Metal site of YcgB (Fig. 7C): YcgB with YeaH, one Zn²⁺ and one Mn²⁺ in the three architectures; the site ion is the
  ion nearest the carboxylate oxygens of E95 and E283 and the imidazole nitrogens of H122 and H127, and a residue
  counts as coordinating when one of these atoms lies within 2.8 Å of that ion
  (`data/processed/structure/metal_site_distances.csv`). *E. coli* YcgB and *T. thermophilus* Q5SK11, each predicted
  alone with one Mn²⁺, were superimposed on the Cα atoms of the four site residues.
- MIDAS screen: YeaH co-folded with each of 446 *E. coli* proteins of at most 800 residues, with one Mn²⁺ and one
  Mg²⁺ (five models); a partner counts as engaging the site when, in the top-ranked model, a carboxylate oxygen of
  one of its aspartates or glutamates lies within 2.6 Å of an ion within 2.8 Å of D256, S258, S260 or T315
  (`data/processed/structure/sub_yeaH_full_scores.tsv`).
- Structural neighbors of the predicted YeaH model: Foldseek (van Kempen *et al*, 2024) against the Protein Data
  Bank (files of 25 July 2025).
- Disorder: fraction of residues with pLDDT below 70 in the AlphaFold Database model of a protein (release v6;
  `data/processed/structure/fig5_structure.tsv`).
- Molecular graphics: PyMOL. The rendered images are in `assets/`.

### Annotation resources

- UniProt annotation of *E. coli* K-12 (export of 18 September 2026) and the UniProt reference proteome UP000000625.
- RegulonDB release 13.5 (Salgado *et al*, 2024); MEROPS (Rawlings *et al*, 2018); Pfam (Mistry *et al*, 2021).

### Genome assemblies (Supplementary Dataset S1)

- Genomic DNA of NCM3722 and of NCM3722 Δ*clpP* Δ*lon*::kan Δ*hslV* was sequenced with long reads, assembled and
  annotated by a sequencing provider (Plasmidsaurus). `build_dataset_S1.py` copies the assemblies and annotation
  under clear names and writes the table of differences; the three `assembly_*` scripts compare the two assemblies.

## License

This repository is released under the MIT License (see `LICENSE`).
