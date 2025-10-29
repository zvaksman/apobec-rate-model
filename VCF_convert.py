#!/usr/bin/env python3
import argparse
import pysam

def parse_args():
    p = argparse.ArgumentParser(description="Generate APOBEC model test_file from somatic VCF")
    p.add_argument("--vcf", required=True, help="Somatic VCF (gz or not, must be indexed if gz)")
    p.add_argument("--ref", required=True, help="Reference FASTA (must have .fai index)")
    p.add_argument("--sample_id", required=True, help="Sample name to store in output")
    p.add_argument("--output", required=True, help="Output test_file name")
    return p.parse_args()

def main():
    args = parse_args()

    vcf = pysam.VariantFile(args.vcf)
    ref = pysam.FastaFile(args.ref)

    total_mut = 0
    total_TC = 0
    total_YTC = 0
    total_RTC = 0

    for rec in vcf:
        # Only SNVs
        if not rec.alts or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
            continue

        ref_base = rec.ref.upper()
        alt_base = rec.alts[0].upper()

        total_mut += 1

        # C->T or C->G counts toward TC
        if ref_base == "C" and alt_base in ("T", "G"):
            total_TC += 1

        # Classify context-based APOBEC motifs (needs upstream base)
        if ref_base in ("C", "G"):
            pos0 = rec.pos - 1  # 0-based
            try:
                upstream = ref.fetch(rec.chrom, pos0 - 1, pos0).upper()
            except:
                continue

            # YTC: C->T/G with upstream T
            if ref_base == "C" and alt_base in ("T", "G") and upstream == "T":
                total_YTC += 1

            # RTC: G->A/C with upstream A
            if ref_base == "G" and alt_base in ("A", "C") and upstream == "A":
                total_RTC += 1

    # Write test_file
    with open(args.output, "w") as out:
        out.write(f"sample_id\t{args.sample_id}\n")
        out.write(f"Total_mutations\t{total_mut}\n")
        out.write(f"Total_TC\t{total_TC}\n")
        out.write(f"Total_YTC\t{total_YTC}\n")
        out.write(f"Total_RTC\t{total_RTC}\n")

    print(f"Done. Wrote: {args.output}")
    print(f"Total_mutations = {total_mut}")
    print(f"Total_TC = {total_TC}")
    print(f"Total_YTC = {total_YTC}")
    print(f"Total_RTC = {total_RTC}")

if __name__ == "__main__":
    main()
