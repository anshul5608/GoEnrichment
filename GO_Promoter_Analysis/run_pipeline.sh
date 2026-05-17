#!/usr/bin/env bash
# run_pipeline.sh
# End-to-end pipeline: annotation → TSS BED → filtered TSS → 500 bp promoters
#
# Usage:
#   bash run_pipeline.sh <annotation.tsv.gz> <hg38.fa>
#
# Requires: samtools, bedtools, python3

set -euo pipefail

ANNOTATION="${1:-human_gene_annotation.tsv.gz}"
GENOME_FA="${2:-hg38.fa}"

GENOME_SIZES="data/hg38.genome"
TSS_RAW="data/tss_raw.bed"
TSS_FILTERED="data/tss_filtered.bed"
PROMOTERS_OUT="output/promoters_500bp.bed"

echo "================================================================"
echo " GO Enrichment — Promoter Extraction Pipeline"
echo "================================================================"

# ── Step 1: Index genome and extract chromosome sizes ──────────────────
echo ""
echo "[Step 1] Indexing genome with samtools..."
samtools faidx "${GENOME_FA}"
cut -f1,2 "${GENOME_FA}.fai" > "${GENOME_SIZES}"
echo "         Chromosome sizes written to ${GENOME_SIZES}"

# ── Step 2: Parse annotation → raw TSS BED ────────────────────────────
echo ""
echo "[Step 2] Parsing annotation file..."
python3 scripts/parse_annotation.py "${ANNOTATION}" "${TSS_RAW}"

# ── Step 3: Filter to valid chromosomes ───────────────────────────────
echo ""
echo "[Step 3] Filtering out unplaced scaffolds..."
python3 scripts/filter_chromosomes.py "${TSS_RAW}" "${GENOME_SIZES}" "${TSS_FILTERED}"

# ── Step 4: Extend 500 bp upstream with bedtools slop ─────────────────
echo ""
echo "[Step 4] Generating 500 bp upstream promoter regions..."
bedtools slop \
    -i  "${TSS_FILTERED}" \
    -g  "${GENOME_SIZES}" \
    -l  500 \
    -r  0 \
    -s \
    > "${PROMOTERS_OUT}"

echo ""
echo "================================================================"
echo " Pipeline complete."
echo "   TSS BED (filtered) : ${TSS_FILTERED}"
echo "   Promoters BED       : ${PROMOTERS_OUT}"
echo "================================================================"
