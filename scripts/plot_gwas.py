#!/usr/bin/env python3
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats


ROMAN_TO_INT = {
    "I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8,
    "IX": 9, "X": 10, "XI": 11, "XII": 12, "XIII": 13, "XIV": 14, "XV": 15, "XVI": 16,
}


def normalize_chr(val):
    s = str(val).replace("chromosome", "").replace("chr", "").strip()
    if s in ROMAN_TO_INT:
        return ROMAN_TO_INT[s]
    try:
        return int(s)
    except ValueError:
        return 99


def load_genes(gff_path):
    genes = []
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom = normalize_chr(parts[0])
            start, end = int(parts[3]), int(parts[4])
            attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
            name = attrs.get("Name", attrs.get("ID", "unknown"))
            genes.append((chrom, start, end, name))
    return pd.DataFrame(genes, columns=["CHR_NUM", "START", "END", "GENE"])


def find_nearest_gene(chrom, pos, genes_df):
    sub = genes_df[genes_df["CHR_NUM"] == chrom]
    if sub.empty:
        return "NA", -1
    overlap = sub[(sub["START"] <= pos) & (sub["END"] >= pos)]
    if not overlap.empty:
        return overlap.iloc[0]["GENE"], 0
    dist = np.minimum(np.abs(sub["START"] - pos), np.abs(sub["END"] - pos))
    idx = dist.idxmin()
    return sub.loc[idx, "GENE"], int(dist.loc[idx])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--glm", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--phenotype", default="YPDCUSO410MM")
    parser.add_argument("--out-manhattan", required=True)
    parser.add_argument("--out-qq", required=True)
    parser.add_argument("--out-hits", required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.glm, sep="\t")
    df = df[df["P"].notna() & (df["P"] > 0)].copy()
    df["CHR_NUM"] = df["#CHROM"].apply(normalize_chr)
    df = df[df["CHR_NUM"] <= 16].sort_values(["CHR_NUM", "POS"]).reset_index(drop=True)
    df["LOG10P"] = -np.log10(df["P"])

    bonf = 0.05 / len(df)
    bonf_line = -np.log10(bonf)

    # --- Manhattan Plot ---
    offsets = {}
    cum = 0
    ticks = []
    for c in sorted(df["CHR_NUM"].unique()):
        offsets[c] = cum
        max_pos = df.loc[df["CHR_NUM"] == c, "POS"].max()
        ticks.append((c, cum + max_pos / 2))
        cum += max_pos + 50000
    df["CUM_POS"] = df["POS"] + df["CHR_NUM"].map(offsets)

    fig, ax = plt.subplots(figsize=(12, 4.5), dpi=150)
    colors = ["#2b5c8f", "#7aa6c2"]
    for i, c in enumerate(sorted(df["CHR_NUM"].unique())):
        sub = df[df["CHR_NUM"] == c]
        ax.scatter(sub["CUM_POS"], sub["LOG10P"], s=6, color=colors[i % 2], alpha=0.8)
    ax.axhline(bonf_line, color="crimson", linestyle="--", linewidth=1, label=f"Bonferroni (p={bonf:.2e})")
    ax.set_xticks([t[1] for t in ticks])
    ax.set_xticklabels([str(t[0]) for t in ticks], fontsize=8)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel(r"$-\log_{10}(P)$")
    ax.set_title(f"GWAS Manhattan Plot — {args.phenotype}")
    ax.legend(loc="upper right", frameon=False)
    plt.tight_layout()
    plt.savefig(args.out_manhattan)
    plt.close()

    # --- QQ Plot ---
    observed = np.sort(df["LOG10P"].values)
    expected = -np.log10(np.linspace(1 / len(df), 1, len(df)))[::-1]
    chisq = stats.chi2.isf(df["P"].values, df=1)
    lambda_gc = np.median(chisq) / stats.chi2.ppf(0.5, df=1)

    fig, ax = plt.subplots(figsize=(5, 5), dpi=150)
    ax.scatter(expected, observed, s=8, color="#2b5c8f", alpha=0.7)
    max_val = max(expected.max(), observed.max())
    ax.plot([0, max_val], [0, max_val], color="crimson", linestyle="--", linewidth=1)
    ax.set_xlabel(r"Expected $-\log_{10}(P)$")
    ax.set_ylabel(r"Observed $-\log_{10}(P)$")
    ax.set_title(f"QQ Plot — {args.phenotype} ($\\lambda_{{GC}} = {lambda_gc:.3f}$)")
    plt.tight_layout()
    plt.savefig(args.out_qq)
    plt.close()

    # --- Top Hits + Gene Annotation ---
    genes_df = load_genes(args.gff)
    top = df.nsmallest(25, "P")[["#CHROM", "POS", "ID", "A1", "BETA", "SE", "P", "LOG10P", "CHR_NUM"]].copy()
    nearest = [find_nearest_gene(r.CHR_NUM, r.POS, genes_df) for r in top.itertuples()]
    top["NEAREST_GENE"] = [x[0] for x in nearest]
    top["DIST_BP"] = [x[1] for x in nearest]
    top["BONFERRONI_SIG"] = top["P"] < bonf
    top.drop(columns=["CHR_NUM"]).to_csv(args.out_hits, sep="\t", index=False)

    print(f"Plotted {len(df)} variants | lambda_GC = {lambda_gc:.3f} | Significant hits: {(df['P'] < bonf).sum()}")


if __name__ == "__main__":
    main()
    