# Day 2 — Modules 7, 8, 9: variant_calling, variant_filtering, variant_annotation

rule variant_calling:
    input:
        bams=expand("results/alignment/{sample}.bam", sample=SAMPLE_IDS),
        bais=expand("results/alignment/{sample}.bam.bai", sample=SAMPLE_IDS),
        ref="data/reference/reference.fasta",
        fai="data/reference/reference.fasta.fai",
    output:
        vcf="results/variants/raw.vcf.gz",
        tbi="results/variants/raw.vcf.gz.tbi",
    threads: config["threads"]["bcftools"]
    log:
        "logs/variants/variant_calling.log",
    shell:
        """
        mkdir -p results/variants logs/variants
        bcftools mpileup \
            --threads {threads} \
            -Ou \
            -f {input.ref} \
            -a FORMAT/AD,FORMAT/DP,FORMAT/SP,INFO/AD \
            {input.bams} 2> {log} \
        | bcftools call \
            --threads {threads} \
            -mv -Oz \
            -o {output.vcf} 2>> {log}
        bcftools index -t {output.vcf} 2>> {log}
        """


rule variant_filtering:
    input:
        vcf="results/variants/raw.vcf.gz",
        tbi="results/variants/raw.vcf.gz.tbi",
        ref="data/reference/reference.fasta",
    output:
        vcf="results/variants/filtered.vcf.gz",
        tbi="results/variants/filtered.vcf.gz.tbi",
        stats="results/variants/filtered.stats.txt",
    threads: config["threads"]["bcftools"]
    log:
        "logs/variants/variant_filtering.log",
    shell:
        """
        bcftools norm --threads {threads} -f {input.ref} -m -any -Ou {input.vcf} 2> {log} \
        | bcftools view \
            --threads {threads} \
            -v snps \
            -m2 -M2 \
            -i 'QUAL>=30 && INFO/DP>=10 && MQ>=30' \
            -Oz -o {output.vcf} 2>> {log}
        bcftools index -t {output.vcf} 2>> {log}
        bcftools stats {output.vcf} > {output.stats} 2>> {log}
        """


rule variant_annotation:
    input:
        vcf="results/variants/filtered.vcf.gz",
        tbi="results/variants/filtered.vcf.gz.tbi",
    output:
        vcf="results/variants/annotated.vcf.gz",
        tbi="results/variants/annotated.vcf.gz.tbi",
        html="results/variants/snpeff_summary.html",
        csv="results/variants/snpeff_summary.csv",
    params:
        db=config["reference"]["snpeff_db"],
    log:
        "logs/variants/variant_annotation.log",
    shell:
        """
        snpEff -Xmx4g \
            -stats {output.html} \
            -csvStats {output.csv} \
            {params.db} \
            {input.vcf} 2> {log} \
        | bgzip -c > {output.vcf}
        bcftools index -t {output.vcf} 2>> {log}
        """