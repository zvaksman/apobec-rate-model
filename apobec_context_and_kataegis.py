#!/usr/bin/env python3

'''
This script processes a somatic mutation VCF file to generate APOBEC mutation 
burden metrics and to detect kataegis (localized hypermutation clusters). The 
output is used as input to the APOBEC rate-based A3A/A3B contribution model and 
also visualizes the presence of clustered mutation events across the genome.

<sample_id>_test_file.txt 




'''



import argparse, sys, pandas as pd, numpy as np
from cyvcf2 import VCF
from pyfaidx import Fasta
import matplotlib.pyplot as plt
from pathlib import Path

def parse_args():
    p = argparse.ArgumentParser(description="Generate APOBEC rate-model test_file and kataegis rainfall plot, with full mutational annotation.")
    p.add_argument("--vcf", required=True, help="Somatic VCF (vcf or vcf.gz)")
    p.add_argument("--ref", required=False, help="Reference FASTA (recommended for context extraction)")
    p.add_argument("--sample_id", required=True, help="Sample name for output files")
    p.add_argument("--N", type=int, default=4, help="Minimum consecutive mutations for cluster (default=4)")
    p.add_argument("--D", type=int, default=2000, help="Max spacing (bp) to define kataegis cluster (default=2000)")
    return p.parse_args()

def warn_no_reference(ref):
    if ref is None:
        print("\n⚠ WARNING: No reference FASTA supplied.")
        print("  Context and APOBEC subtype (YTC / RTC) classification will be approximate.")
        print("  Strongly recommended: provide --ref\n")

def get_trinuc(ref_fasta, chrom, pos):
    # pos is 1-based; retrieve (pos-1, pos, pos+1)
    try:
        return ref_fasta[chrom][pos-2:pos+1].seq.upper()  # 0-based indexing
    except:
        return None

def classify_apobec(ref_base, trinuc):
    # trinuc is N[REF]N, so upstream base = trinuc[1]
    if trinuc and len(trinuc) == 3:
        upstream = trinuc[1]
        if ref_base == "C" and upstream in ("C", "T"):
            return "YTC"
        if ref_base == "G" and upstream in ("A", "G"):
            return "RTC"
    return "OTHER"

def detect_clusters(df, N, D):
    df = df.sort_values(["chrom", "pos"])
    df["is_cluster"] = False
    groups = []
    i = 0
    while i < len(df):
        j = i + 1
        while j < len(df) and df.iloc[j]["chrom"] == df.iloc[i]["chrom"] and \
              (df.iloc[j]["pos"] - df.iloc[j-1]["pos"]) <= D:
            j += 1
        if j - i >= N:
            df.loc[df.index[i:j], "is_cluster"] = True
            groups.append(df.iloc[i:j])
        i = j
    return df, groups

def main():
    args = parse_args()
    warn_no_reference(args.ref)

    ref = Fasta(args.ref) if args.ref else None
    v = VCF(args.vcf)

    rows = []
    for rec in v:
        if len(rec.REF) == 1 and len(rec.ALT[0]) == 1:
            chrom, pos = rec.CHROM, rec.POS
            ref_base = rec.REF.upper()
            alt_base = rec.ALT[0].upper()

            trinuc = get_trinuc(ref, chrom, pos) if ref else None
            context_type = classify_apobec(ref_base, trinuc)

            rows.append((chrom, pos, ref_base, alt_base, trinuc, context_type))

    df = pd.DataFrame(rows, columns=["chrom","pos","ref","alt","trinuc","context"])

    total_mut = len(df)
    total_ytc = (df["context"] == "YTC").sum()
    total_rtc = (df["context"] == "RTC").sum()

    # Required APOBEC test_file
    with open(f"{args.sample_id}_test_file.txt","w") as out:
        out.write(f"sample_id {args.sample_id}\n")
        out.write(f"Total_mutations {total_mut}\n")
        out.write(f"Total_TC {total_ytc + total_rtc}\n")
        out.write(f"Total_YTC {total_ytc}\n")
        out.write(f"Total_RTC {total_rtc}\n")

    # Kataegis cluster detection
    df, clusters = detect_clusters(df, args.N, args.D)

    # Save annotated mutation table
    df.to_csv(f"{args.sample_id}_annotated_mutations.tsv", sep="\t", index=False)

    # Cluster intervals
    with open(f"{args.sample_id}_clusters.bed","w") as bed:
        for group in clusters:
            chrom = group.iloc[0]["chrom"]
            start = group["pos"].min() - 1
            end = group["pos"].max()
            bed.write(f"{chrom}\t{start}\t{end}\tKATAEGIS\n")

    # Rainfall plot
    df["dist"] = df.groupby("chrom")["pos"].diff().abs()
    df["color"] = df["context"].map({"YTC":"red","RTC":"blue"}).fillna("gray")
    df["edge"] = df["is_cluster"].map({True:"black", False:"none"})

    plt.figure(figsize=(14,6))
    plt.scatter(df["pos"], df["dist"], c=df["color"], edgecolors=df["edge"], alpha=0.75)
    plt.yscale("log")
    plt.xlabel("Genomic Position (bp)")
    plt.ylabel("Inter-mutation Distance (log scale)")
    plt.title(f"{args.sample_id} — Rainfall Plot (Context + Kataegis)")
    plt.savefig(f"{args.sample_id}_rainfall_plot.png", dpi=300)
    plt.close()

    print("\n✅ Completed Successfully.\nGenerated:")
    print(f"  {args.sample_id}_test_file.txt")
    print(f"  {args.sample_id}_annotated_mutations.tsv")
    print(f"  {args.sample_id}_clusters.bed")
    print(f"  {args.sample_id}_rainfall_plot.png\n")

if __name__ == "__main__":
    main()


