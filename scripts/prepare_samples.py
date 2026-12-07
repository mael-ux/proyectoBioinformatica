#!/usr/bin/env python3
import argparse
import os
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ena", default="data/metadata/ena_ERP014555.tsv")
    parser.add_argument("--table-s1", default="data/metadata/Table_S1_Peter2018.xls")
    parser.add_argument("--phenotypes", default="data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz")
    parser.add_argument("--phenotype-col", default="YPDCUSO410MM")
    parser.add_argument("--n-samples", type=int, default=2)
    parser.add_argument("--out-mapping", default="config/sample_id_mapping.tsv")
    parser.add_argument("--out-samples", default="config/samples.tsv")
    args = parser.parse_args()

    s1 = pd.read_excel(args.table_s1, skiprows=3)
    s1["Isolate name"] = s1["Isolate name"].astype(str).str.strip()
    s1["Standardized name"] = s1["Standardized name"].astype(str).str.strip()
    diploids = s1[
        (s1["Ploidy"] == 2) &
        (s1["Aneuploidies"].astype(str).str.lower().str.contains("euploid"))
    ].copy()

    pheno = pd.read_csv(args.phenotypes, sep="\t", index_col=0)
    pheno.index = pheno.index.astype(str).str.strip()
    if args.phenotype_col not in pheno.columns:
        raise ValueError(f"Phenotype '{args.phenotype_col}' not found.")
    valid_pheno_ids = set(pheno[pheno[args.phenotype_col].notna()].index)

    ena = pd.read_csv(args.ena, sep="\t")
    ena = ena[(ena["library_layout"] == "PAIRED") & ena["fastq_ftp"].notna()].copy()
    ena["urls"] = ena["fastq_ftp"].str.split(";")
    ena = ena[ena["urls"].apply(len) == 2].copy()
    ena["isolate_name"] = (
        ena["sample_title"]
        .astype(str)
        .str.replace(r"^1002 Saccharomyces cerevisiae genomes project,\s*sample\s*", "", regex=True)
        .str.strip()
    )
    ena["total_bytes"] = ena["fastq_bytes"].apply(
        lambda x: sum(int(b) for b in str(x).split(";") if b.isdigit())
    )

    run_counts = ena["isolate_name"].value_counts()
    ena_single = ena[ena["isolate_name"].isin(run_counts[run_counts == 1].index)].copy()

    merged = diploids.merge(ena_single, left_on="Isolate name", right_on="isolate_name", how="inner")
    merged = merged[merged["Standardized name"].isin(valid_pheno_ids)].copy()
    merged = merged.drop_duplicates(subset=["Standardized name"]).sort_values("total_bytes")

    all_diploid_pheno = diploids[diploids["Standardized name"].isin(valid_pheno_ids)].drop_duplicates(
        subset=["Standardized name"]
    )
    run_lookup = merged.set_index("Standardized name")["run_accession"].to_dict()

    mapping_df = pd.DataFrame({
        "canonical_id": all_diploid_pheno["Standardized name"],
        "phenotype_id": all_diploid_pheno["Standardized name"],
        "run_accession": all_diploid_pheno["Standardized name"].map(run_lookup).fillna("NA"),
        "published_vcf_id": all_diploid_pheno["Standardized name"],
    })
    os.makedirs(os.path.dirname(args.out_mapping), exist_ok=True)
    mapping_df.to_csv(args.out_mapping, sep="\t", index=False)

    selected = merged.head(args.n_samples).copy()
    samples_df = pd.DataFrame({
        "sample_id": selected["Standardized name"],
        "run_accession": selected["run_accession"],
        "fastq_1": selected["run_accession"].apply(lambda r: f"data/raw/{r}_1.fastq.gz"),
        "fastq_2": selected["run_accession"].apply(lambda r: f"data/raw/{r}_2.fastq.gz"),
        "fastq_1_url": selected["urls"].apply(lambda u: f"https://{u[0]}"),
        "fastq_2_url": selected["urls"].apply(lambda u: f"https://{u[1]}"),
        "size_mb": (selected["total_bytes"] / 1e6).round(1),
    })
    samples_df.to_csv(args.out_samples, sep="\t", index=False)

    print(f"Wrote {len(mapping_df)} diploid euploid strains to {args.out_mapping}")
    print(f"Selected {len(samples_df)} FASTQ strains for {args.out_samples}:")
    print(samples_df[["sample_id", "run_accession", "size_mb"]].to_string(index=False))


if __name__ == "__main__":
    main()