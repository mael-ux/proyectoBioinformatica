# Day 3 — Modules 10, 11, 12: GWAS prep, QC + PCA, PLINK 2 GLM, Manhattan/QQ plots

PHENO = config["phenotype"]

rule extract_gwas_matrix:
    input:
        tar="data/gwas_matrix/1011GWASMatrix.tar.gz",
    output:
        bed="data/gwas_matrix/1011GWAS_matrix.bed",
        bim="data/gwas_matrix/1011GWAS_matrix.bim",
        fam="data/gwas_matrix/1011GWAS_matrix.fam",
    log:
        "logs/gwas/extract_gwas_matrix.log",
    shell:
        """
        tar -xzf {input.tar} -C data/gwas_matrix 2> {log}
        """


rule prepare_gwas_inputs:
    input:
        fam="data/gwas_matrix/1011GWAS_matrix.fam",
        mapping="config/sample_id_mapping.tsv",
        pheno="data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz",
    output:
        keep="results/gwas/keep_samples.txt",
        pheno="results/gwas/pheno.tsv",
    params:
        phenotype=PHENO,
    log:
        "logs/gwas/prepare_gwas_inputs.log",
    shell:
        """
        mkdir -p results/gwas logs/gwas
        python3 scripts/prepare_gwas_inputs.py \
            --fam {input.fam} \
            --mapping {input.mapping} \
            --phenotypes {input.pheno} \
            --phenotype-col {params.phenotype} \
            --out-keep {output.keep} \
            --out-pheno {output.pheno} \
            > {log} 2>&1
        """


rule gwas_qc_and_pca:
    input:
        bed="data/gwas_matrix/1011GWAS_matrix.bed",
        bim="data/gwas_matrix/1011GWAS_matrix.bim",
        fam="data/gwas_matrix/1011GWAS_matrix.fam",
        keep="results/gwas/keep_samples.txt",
    output:
        pgen="results/gwas/yeast_qc.pgen",
        pvar="results/gwas/yeast_qc.pvar",
        psam="results/gwas/yeast_qc.psam",
        eigenvec="results/gwas/yeast_pca.eigenvec",
        eigenval="results/gwas/yeast_pca.eigenval",
    params:
        bprefix="data/gwas_matrix/1011GWAS_matrix",
        qc_prefix="results/gwas/yeast_qc",
        prune_prefix="results/gwas/yeast_pruned",
        pca_prefix="results/gwas/yeast_pca",
    threads: config["threads"]["plink"]
    log:
        "logs/gwas/gwas_qc_and_pca.log",
    shell:
        """
        plink2 --bfile {params.bprefix} \
            --chr-set 16 --allow-extra-chr \
            --keep {input.keep} \
            --maf 0.05 --geno 0.05 --mind 0.1 \
            --threads {threads} \
            --make-pgen --out {params.qc_prefix} > {log} 2>&1

        plink2 --pfile {params.qc_prefix} \
            --chr-set 16 --allow-extra-chr \
            --indep-pairwise 50 5 0.5 \
            --threads {threads} \
            --out {params.prune_prefix} >> {log} 2>&1

        plink2 --pfile {params.qc_prefix} \
            --chr-set 16 --allow-extra-chr \
            --extract {params.prune_prefix}.prune.in \
            --pca 10 \
            --threads {threads} \
            --out {params.pca_prefix} >> {log} 2>&1
        """


rule gwas_association:
    input:
        pgen="results/gwas/yeast_qc.pgen",
        pvar="results/gwas/yeast_qc.pvar",
        psam="results/gwas/yeast_qc.psam",
        pheno="results/gwas/pheno.tsv",
        eigenvec="results/gwas/yeast_pca.eigenvec",
    output:
        glm=f"results/gwas/gwas_results.{PHENO}.glm.linear",
    params:
        qc_prefix="results/gwas/yeast_qc",
        out_prefix="results/gwas/gwas_results",
    threads: config["threads"]["plink"]
    log:
        "logs/gwas/gwas_association.log",
    shell:
        """
        plink2 --pfile {params.qc_prefix} \
            --chr-set 16 --allow-extra-chr \
            --pheno {input.pheno} \
            --covar {input.eigenvec} \
            --covar-variance-standardize \
            --glm hide-covar \
            --threads {threads} \
            --out {params.out_prefix} > {log} 2>&1
        """


rule gwas_plots_and_hits:
    input:
        glm=f"results/gwas/gwas_results.{PHENO}.glm.linear",
        gff="data/reference/annotation.gff3",
    output:
        manhattan=f"results/figures/manhattan_{PHENO}.png",
        qq=f"results/figures/qq_{PHENO}.png",
        hits=f"results/gwas/top_hits_{PHENO}.tsv",
    params:
        phenotype=PHENO,
    log:
        "logs/gwas/gwas_plots_and_hits.log",
    shell:
        """
        mkdir -p results/figures
        python3 scripts/plot_gwas.py \
            --glm {input.glm} \
            --gff {input.gff} \
            --phenotype {params.phenotype} \
            --out-manhattan {output.manhattan} \
            --out-qq {output.qq} \
            --out-hits {output.hits} \
            > {log} 2>&1
        """