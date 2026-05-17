# Promoter Region Extraction for GO Enrichment Analysis

Extract strand-aware 500 bp promoter regions from human gene annotation data (hg38) as a precursor to GO (Gene Ontology) enrichment analysis.

---

## Objective

Given a compressed human gene annotation file, generate a clean BED file of TSS coordinates and extend each TSS 500 bp upstream in a strand-aware manner to define promoter regions for downstream motif and functional enrichment studies.

---

## Project Structure

```
GO_Promoter_Analysis/
├── scripts/
│   ├── parse_annotation.py      # Parse annotation TSV → raw TSS BED
│   └── filter_chromosomes.py    # Remove unplaced scaffolds
├── data/
│   ├── hg38.genome              # Chromosome sizes (from samtools faidx)
│   └── tss_filtered.bed         # Final filtered TSS coordinates
├── output/
│   └── promoters_500bp.bed      # Strand-aware 500 bp promoter regions
├── run_pipeline.sh              # Full end-to-end shell pipeline
└── README.md
```

---

## Environment Setup

Create and activate a conda environment with required bioinformatics tools:

```bash
mamba create -n promoter_env python=3.12
mamba activate promoter_env
mamba install -c bioconda bedtools samtools
```

---

## Input Data

**Human genome assembly (hg38)**
Downloaded from UCSC Genome Browser:
```
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
```

**Gene annotation file**
```
human_gene_annotation.tsv.gz
```

Expected TSV columns (0-indexed):

| Index | Field |
|-------|-------|
| 4 | Chromosome (e.g. `1`, `X`, `MT`) |
| 5 | Strand (`1` = forward, `-1` = reverse) |
| 6 | Gene name |
| 7 | TSS position |

---

## Pipeline

### Step 1 — Genome Index & Chromosome Sizes

```bash
samtools faidx hg38.fa
cut -f1,2 hg38.fa.fai > data/hg38.genome
```

### Step 2 — Parse Annotation → TSS BED

```bash
python3 scripts/parse_annotation.py human_gene_annotation.tsv.gz data/tss_raw.bed
```

Produces a 6-column BED file:

| Column | Content |
|--------|---------|
| 1 | Chromosome (`chrX`, `chrM`, …) |
| 2 | TSS start |
| 3 | TSS end (= TSS + 1) |
| 4 | Name: `chrX@start-end\|gene` |
| 5 | Score placeholder (`.`) |
| 6 | Strand (`+` / `-`) |

### Step 3 — Filter to Valid Chromosomes

```bash
python3 scripts/filter_chromosomes.py data/tss_raw.bed data/hg38.genome data/tss_filtered.bed
```

Removes scaffolds and patches absent from the genome index that would cause `bedtools slop` to fail.

### Step 4 — Extend 500 bp Upstream with bedtools slop

```bash
bedtools slop \
    -i  data/tss_filtered.bed \
    -g  data/hg38.genome \
    -l  500 \
    -r  0 \
    -s \
    > output/promoters_500bp.bed
```

The `-s` flag enables strand-aware extension:

- `+` strand → 500 bp subtracted from start (toward smaller coordinates)
- `-` strand → 500 bp added to end (toward larger coordinates)

---

## Running Everything at Once

```bash
bash run_pipeline.sh human_gene_annotation.tsv.gz hg38.fa
```

---

## Output

### `data/tss_filtered.bed`
222,572 TSS records across standard chromosomes.

```
chrM    577    578    chrM@577-578|MT-TF      .    +
chrM    648    649    chrM@648-649|MT-RNR1    .    +
chrM    4400   4401   chrM@4400-4401|MT-TQ    .    -
```

### `output/promoters_500bp.bed`
222,572 promoter regions, each spanning 500 bp upstream of TSS.

```
chrM    77     578    chrM@577-578|MT-TF      .    +
chrM    148    649    chrM@648-649|MT-RNR1    .    +
chrM    4400   4901   chrM@4400-4401|MT-TQ    .    -
```

For the negative strand gene `MT-TQ`, the region extends from 4400 → 4901 (toward larger coordinates), confirming correct strand-aware behaviour.

---

## Strand-Aware Extension — Explained

```
+ strand gene:
    Genome:   ──────────[TSS]────────────────────>
    Promoter: ──[←500bp─][TSS]

- strand gene:
    Genome:   <────────────────────[TSS]──────────
    Promoter:                      [TSS][─500bp→]──
```

---

## Downstream Use

The `promoters_500bp.bed` file is ready for:
- Motif discovery (`MEME`, `HOMER`)
- GO / pathway enrichment (via associated gene lists)
- Transcription factor binding site analysis
- Integration with ChIP-seq peak files using `bedtools intersect`
