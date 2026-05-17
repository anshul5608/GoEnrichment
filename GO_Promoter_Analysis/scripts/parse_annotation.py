import gzip
import sys
import os

"""
parse_annotation.py

Reads a gzip-compressed human gene annotation TSV and writes a 6-column
strand-aware TSS BED file.

Usage:
    python parse_annotation.py <annotation.tsv.gz> <output_tss.bed>

Expected TSV columns (0-indexed):
    4  → chromosome (e.g. 1, X, MT)
    5  → strand     (1 = forward, -1 = reverse)
    6  → gene name
    7  → TSS position
"""

MITOCHONDRIAL_ALIASES = {"MT", "chrMT"}

def chrom_label(raw):
    raw = str(raw).strip()
    if raw in MITOCHONDRIAL_ALIASES:
        return "chrM"
    if raw.startswith("chr"):
        return raw
    return "chr" + raw

def strand_symbol(raw):
    raw = str(raw).strip()
    if raw in ("-1", "-"):
        return "-"
    return "+"

def build_name(chrom, start, end, gene):
    return f"{chrom}@{start}-{end}|{gene}"

def parse_and_write(annotation_path, output_path):
    written = 0
    skipped = 0

    with gzip.open(annotation_path, "rt") as fh, open(output_path, "w") as out:
        header = fh.readline()

        for line_num, line in enumerate(fh, start=2):
            cols = line.rstrip("\n").split("\t")

            if len(cols) < 8:
                skipped += 1
                continue

            raw_chrom  = cols[4]
            raw_strand = cols[5]
            gene_name  = cols[6].strip()
            raw_tss    = cols[7].strip()

            if not raw_tss or not gene_name or raw_strand in ("", "-1") and raw_tss == "":
                skipped += 1
                continue

            try:
                tss_pos = int(raw_tss)
            except ValueError:
                skipped += 1
                continue

            chrom  = chrom_label(raw_chrom)
            strand = strand_symbol(raw_strand)
            start  = tss_pos
            end    = tss_pos + 1
            name   = build_name(chrom, start, end, gene_name)

            out.write(f"{chrom}\t{start}\t{end}\t{name}\t.\t{strand}\n")
            written += 1

    print(f"Done. Records written : {written}")
    print(f"       Records skipped: {skipped}")
    print(f"       Output file    : {output_path}")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python parse_annotation.py <annotation.tsv.gz> <output_tss.bed>")
        sys.exit(1)

    annotation_file = sys.argv[1]
    output_file     = sys.argv[2]

    if not os.path.isfile(annotation_file):
        print(f"Error: file not found — {annotation_file}")
        sys.exit(1)

    parse_and_write(annotation_file, output_file)
