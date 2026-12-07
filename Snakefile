import pandas as pd

configfile: "config.yaml"

SAMPLES = pd.read_csv("config/samples.tsv", sep="\t").set_index("sample_id", drop=False)
SAMPLE_IDS = SAMPLES["sample_id"].tolist()
PHENO = config["phenotype"]

wildcard_constraints:
    sample="[^./]+",

include: "modules/preprocessing/day1_data_qc.smk"
include: "modules/alignment/day1_align_bam.smk"
include: "modules/variants/day2_variants.smk"
include: "modules/gwas/day3_gwas.smk"

rule all:
    input:
        # Day 1: QC & Alignment
        expand("results/qc/{sample}_fastp.html", sample=SAMPLE_IDS),
        expand("results/alignment/{sample}.bam", sample=SAMPLE_IDS),
        expand("results/alignment/{sample}.bam.bai", sample=SAMPLE_IDS),
        expand("results/alignment/{sample}.flagstat.txt", sample=SAMPLE_IDS),
        expand("results/alignment/{sample}.coverage.tsv", sample=SAMPLE_IDS),
        # Day 2: Variant Calling, Filtering & Annotation
        "results/variants/filtered.vcf.gz",
        "results/variants/filtered.stats.txt",
        "results/variants/annotated.vcf.gz",
        "results/variants/snpeff_summary.html",
        # Day 3: Population GWAS & Plots
        f"results/figures/manhattan_{PHENO}.png",
        f"results/figures/qq_{PHENO}.png",
        f"results/gwas/top_hits_{PHENO}.tsv",