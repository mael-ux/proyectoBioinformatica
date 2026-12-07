# Day 1 — Modules 5 & 6: alignment, bam_processing

rule alignment:
    input:
        r1="results/qc/{sample}_R1.clean.fastq.gz",
        r2="results/qc/{sample}_R2.clean.fastq.gz",
        ref="data/reference/reference.fasta",
        idx=multiext("data/reference/reference.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa"),
    output:
        bam=temp("results/alignment/{sample}.namesort.bam"),
    params:
        rg=lambda wc: f"@RG\\tID:{SAMPLES.loc[wc.sample, 'run_accession']}\\tSM:{wc.sample}\\tPL:ILLUMINA",
    threads: config["threads"]["bwa"]
    log:
        "logs/alignment/{sample}.log",
    shell:
        """
        mkdir -p results/alignment logs/alignment
        bwa mem -t {threads} -R '{params.rg}' {input.ref} {input.r1} {input.r2} 2> {log} \
            | samtools fixmate -m -@ {threads} - - 2>> {log} \
            | samtools sort -@ {threads} -o {output.bam} - 2>> {log}
        """


rule bam_processing:
    input:
        bam="results/alignment/{sample}.namesort.bam",
    output:
        bam="results/alignment/{sample}.bam",
        bai="results/alignment/{sample}.bam.bai",
        flagstat="results/alignment/{sample}.flagstat.txt",
        coverage="results/alignment/{sample}.coverage.tsv",
    threads: config["threads"]["samtools"]
    log:
        "logs/bam_processing/{sample}.log",
    shell:
        """
        mkdir -p logs/bam_processing
        samtools markdup -@ {threads} {input.bam} {output.bam} 2> {log}
        samtools index -@ {threads} {output.bam} 2>> {log}
        samtools flagstat {output.bam} > {output.flagstat} 2>> {log}
        samtools coverage {output.bam} > {output.coverage} 2>> {log}
        """