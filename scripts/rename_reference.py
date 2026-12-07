#!/usr/bin/env python3
import gzip
import sys

raw_fna, raw_gff, out_fasta, out_gff = sys.argv[1:5]

chr_map = {
    "NC_001133.9": "I",   "NC_001134.8": "II",  "NC_001135.5": "III", "NC_001136.10": "IV",
    "NC_001137.3": "V",   "NC_001138.5": "VI",  "NC_001139.9": "VII", "NC_001140.6": "VIII",
    "NC_001141.2": "IX",  "NC_001142.9": "X",   "NC_001143.9": "XI",  "NC_001144.5": "XII",
    "NC_001145.3": "XIII","NC_001146.8": "XIV", "NC_001147.6": "XV",  "NC_001148.4": "XVI",
}

keep = False
with gzip.open(raw_fna, "rt") as fin, open(out_fasta, "w") as fout:
    for line in fin:
        if line.startswith(">"):
            acc = line[1:].split()[0]
            if acc in chr_map:
                keep = True
                fout.write(f">{chr_map[acc]}\n")
            else:
                keep = False
        elif keep:
            fout.write(line)

with gzip.open(raw_gff, "rt") as fin, open(out_gff, "w") as fout:
    for line in fin:
        if line.startswith("#"):
            fout.write(line)
        else:
            parts = line.split("\t")
            if parts[0] in chr_map:
                parts[0] = chr_map[parts[0]]
                fout.write("\t".join(parts))
                