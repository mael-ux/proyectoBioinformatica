#!/usr/bin/env python3
import argparse
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fam", required=True)
    parser.add_argument("--mapping", default="config/sample_id_mapping.tsv")
    parser.add_argument("--phenotypes", default="data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz")
    parser.add_argument("--phenotype-col", default="YPDCUSO410MM")
    parser.add_argument("--out-keep", required=True)
    parser.add_argument("--out-pheno", required=True)
    args = parser.parse_args()

    fam = pd.read_csv(args.fam, sep=r"\s+", header=None, usecols=[0, 1], names=["FID", "IID"], dtype=str)
    mapping = pd.read_csv(args.mapping, sep="\t", dtype=str)
    valid_diploids = set(mapping["canonical_id"].str.strip())

    pheno = pd.read_csv(args.phenotypes, sep="\t", index_col=0)
    pheno.index = pheno.index.astype(str).str.strip()
    pheno_series = pheno[args.phenotype_col].dropna()

    # Match FAM IIDs against diploid euploids with valid phenotypes
    matched = fam[fam["IID"].isin(valid_diploids) & fam["IID"].isin(pheno_series.index)].copy()
    matched[args.phenotype_col] = matched["IID"].map(pheno_series)

    matched[["FID", "IID"]].to_csv(args.out_keep, sep="\t", index=False, header=False)

    out_pheno = matched[["FID", "IID", args.phenotype_col]].rename(columns={"FID": "#FID"})
    out_pheno.to_csv(args.out_pheno, sep="\t", index=False)

    print(f"Matched {len(matched)} diploid euploid strains for GWAS ({args.phenotype_col}).")


if __name__ == "__main__":
    main()