# APOBEC Rate-Based Mutation Model + Context Annotation + Kataegis Detection

This repository provides tools to:
1. Generate mutation context counts needed for the A3A/A3B **rate-based APOBEC contribution model**.
2. Detect and visualize **kataegis** (localized mutation hyperclusters).
3. Produce the required `test_file` input for the A3A/A3B model, rainfall plots, cluster BED files, and mutation annotation tables.

---

## Installation (Conda)


conda env create -f apobec_env.yml
conda activate apobec_env

reference files required:
    GRCh38.fa
    GRCh38.fa.fai   ← index (generated below)
    GRCh38.fa.gz    ← (optional compressed copy)

example:
    Download your reference and process it as below
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
gunzip hg38.fa.gz
samtools faidx GRCh38.fa
    -- important ** chrom naming must match the vcf **
## Quick run info

python3 apobec_context_and_kataegis.py \
  --vcf tumor_sample.somatic.vcf.gz \
  --ref GRCh38.fa \
  --sample_id SAMPLE123


python3 APOBEC_eval.py --test_file <sample_id>_test_file.txt

        -- Note: <sample_id>_test_file.txt is one of the outputs from `apobec_context_and_kataegis.py`


## Overview

**APOBEC3A and APOBEC3B** are cytidine deaminases that introduce mutations primarily in **YTC** and **RTC** trinucleotide contexts:

| Context | Meaning | Typically Associated With |
|--------|---------|--------------------------|
| **YTC** | `[C/T]TC`, upstream pyrimidine | APOBEC3A-like activity |
| **RTC** | `[A/G]TC`, upstream purine   | APOBEC3B-like activity |

This workflow:
- Extracts **YTC** and **RTC** counts from a somatic VCF.
- Generates the `test_file` needed for the APOBEC rate-model.
- Optionally uses a reference FASTA to determine true upstream bases.
- Detects kataegis clusters using mutation distance thresholds.
- Outputs a **rainfall plot** highlighting mutation density.
- Produces cluster regions (`.bed`) and annotated mutation tables.

---

## Input Requirements

| Input | Description | Required |
|-------|-------------|----------|
| `--vcf` | Somatic VCF (`.vcf` or `.vcf.gz`) | ✅ Yes |
| `--sample_id` | Identifier used for output file naming | ✅ Yes |
| `--ref` | Reference FASTA (`.fa`, `.fasta`) | ⚠ Recommended (improves context accuracy) |

If no reference FASTA is provided, context classification uses VCF-ref only, which is **less accurate**.

---

## Output Files

| Output File | Description |
|------------|-------------|
| `<sample_id>_test_file.txt` | Input file for APOBEC rate-model |
| `<sample_id>_annotated_mutations.tsv` | All SNVs + classified contexts + cluster assignment |
| `<sample_id>_clusters.bed` | Regions of kataegis hypermutation |
| `<sample_id>_rainfall_plot.png` | Log-scale intermutation distance plot |

# apobec-rate-model
# apobec-rate-model
