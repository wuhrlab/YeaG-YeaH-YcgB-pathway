"""Supplementary Dataset S1: genome assemblies of NCM3722 and of the triple protease knockout.

Nothing is computed here: the assembly FASTA, the annotation (GFF3 and table) and the sequencing summary of each of the two
samples (data/processed/genome_assemblies/) are copied under clear names, with a README and the list of the differences
between the two assemblies. The differences are those found by assembly_base_level_differences.py,
assembly_check_deletions.py and assembly_other_differences.py (same folder), written out here as a table.

Usage:  python -I -B code/supplementary_tables/build_dataset_S1.py
Writes output/tables/Dataset_S1_genome_assemblies/ and output/tables/Dataset_S1_genome_assemblies.zip.
"""
import hashlib, os, shutil, sys, zipfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
SRC = paths.data("genome_assemblies")
OUT = paths.table("Dataset_S1_genome_assemblies")
SAMPLES = {"PDDR88_1_NCM3722_gDNA": "NCM3722_parent", "PDDR88_2_NCM3722___ClpP__Lon__HslV__gDNA": "NCM3722_dclpP_dlon_dhslV"}
if os.path.isdir(OUT): shutil.rmtree(OUT)
os.makedirs(OUT)
rows = []
for s, name in SAMPLES.items():
    os.makedirs(f"{OUT}/{name}")
    for ext in ("fna", "gff3", "tsv"):
        shutil.copyfile(f"{SRC}/{s}/annotation/{s}.{ext}", f"{OUT}/{name}/{name}.{ext}")
    shutil.copyfile(f"{SRC}/{s}/{s}_summary.txt", f"{OUT}/{name}/{name}_sequencing_summary.txt")
    seqs, cur = {}, None
    for line in open(f"{OUT}/{name}/{name}.fna"):
        if line.startswith(">"): cur = line[1:].split()[0]; seqs[cur] = 0
        else: seqs[cur] += len(line.strip())
    rows.append((name, s, seqs))
DIFF = [("locus (gene order of the parent)", "triple knockout", "reading"),
        ("hslU .. ftsN", "hslV coding sequence absent (about 505 bp); one FRT scar in its place", "scarred deletion of hslV"),
        ("tig .. clpX", "clpP coding sequence absent (about 600 bp); start codon followed by one FRT scar", "scarred deletion of clpP"),
        ("sraA .. hupB", "lon coding sequence absent (about 2,340 bp); about 1,310 bp of foreign DNA, aph(3')-IIa between two FRT sites", "lon::kan, cassette kept"),
        ("tabA .. yjgL", "IS1 element inserted (777 bp)", "the one difference outside the three loci; intergenic")]
with open(f"{OUT}/differences_between_the_assemblies.tsv", "w") as f:
    for r in DIFF: f.write("\t".join(r) + "\n")
with open(f"{OUT}/README.txt", "w") as f:
    f.write("Supplementary Dataset S1. Genome assemblies of Escherichia coli NCM3722 and of NCM3722 delta-clpP delta-lon::kan delta-hslV\n"
            "(the triple protease knockout whose protein turnover data are re-analyzed in this study).\n\n"
            "Genomic DNA of both strains was sequenced with long reads and assembled and annotated by Plasmidsaurus (order PDDR88,\n"
            "results of 13 and 14 June 2024). Files per strain: assembly (.fna), annotation (.gff3 and .tsv) and the sequencing summary.\n\n")
    for name, s, seqs in rows:
        f.write(f"{name}/   (sample name of the order: {s})\n")
        for c, n in seqs.items(): f.write(f"    {c}: {n:,} bp\n")
    f.write("\ndifferences_between_the_assemblies.tsv: every difference found between the two assemblies when all 31-mers of both\n"
            "strands are compared (consensus level). Three further runs of differing 31-mers are the points at which the circular\n"
            "contigs were opened and are not differences. No 31-mer of the wild-type clpP, lon or hslV coding sequence occurs\n"
            "anywhere in the assembly of the knockout. Raw reads are not part of this dataset.\n")
z = OUT + ".zip"
if os.path.exists(z): os.remove(z)
with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
    for root, _, files in sorted(os.walk(OUT)):
        for fn in sorted(files): zf.write(os.path.join(root, fn), arcname=os.path.relpath(os.path.join(root, fn), os.path.dirname(OUT)))
print(open(f"{OUT}/README.txt").read())
print(z, f"{os.path.getsize(z) / 1e6:.1f} MB", "md5", hashlib.md5(open(z, "rb").read()).hexdigest())
