# Day 1 — Modules 2, 3, 4: download_fastq, prepare_reference, read_qc

rule download_fastq:
    output:
        r1="data/raw/{sample}_1.fastq.gz",
        r2="data/raw/{sample}_2.fastq.gz",
    params:
        url1=lambda wc: SAMPLES.loc[wc.sample, "fastq_1_url"],
        url2=lambda wc: SAMPLES.loc[wc.sample, "fastq_2_url"],
    log:
        "logs/download_fastq/{sample}.log",
    shell:
        """
        mkdir -p data/raw logs/download_fastq
        curl -fL --retry 10 --retry-delay 10 --retry-all-errors -C - "{params.url1}" -o {output.r1} 2> {log}
        curl -fL --retry 10 --retry-delay 10 --retry-all-errors -C - "{params.url2}" -o {output.r2} 2>> {log}
        """


rule prepare_reference:
    output:
        fasta="data/reference/reference.fasta",
        fai="data/reference/reference.fasta.fai",
        bwa_idx=multiext("data/reference/reference.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa"),
        gff="data/reference/annotation.gff3",
    params:
        fasta_url=config["reference"]["fasta_url"],
        gff_url=config["reference"]["gff_url"],
    log:
        "logs/prepare_reference.log",
    shell:
        """
        mkdir -p data/reference logs
        curl -fL "{params.fasta_url}" -o data/reference/raw.fna.gz 2> {log}
        curl -fL "{params.gff_url}" -o data/reference/raw.gff.gz 2>> {log}
        python3 scripts/rename_reference.py data/reference/raw.fna.gz data/reference/raw.gff.gz {output.fasta} {output.gff} >> {log} 2>&1
        samtools faidx {output.fasta} 2>> {log}
        bwa index {output.fasta} 2>> {log}
        rm -f data/reference/raw.fna.gz data/reference/raw.gff.gz
        """


rule read_qc:
    input:
        r1="data/raw/{sample}_1.fastq.gz",
        r2="data/raw/{sample}_2.fastq.gz",
    output:
        r1="results/qc/{sample}_R1.clean.fastq.gz",
        r2="results/qc/{sample}_R2.clean.fastq.gz",
        html="results/qc/{sample}_fastp.html",
        json="results/qc/{sample}_fastp.json",
    threads: config["threads"]["fastp"]
    log:
        "logs/read_qc/{sample}.log",
    shell:
        """
        mkdir -p results/qc logs/read_qc
        fastp \
            -i {input.r1} -I {input.r2} \
            -o {output.r1} -O {output.r2} \
            -q 20 -l 50 \
            --detect_adapter_for_pe \
            --thread {threads} \
            --html {output.html} \
            --json {output.json} \
            2> {log}
        """
