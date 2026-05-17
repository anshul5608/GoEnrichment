import sys
import os

"""
filter_chromosomes.py

Keeps only BED records whose chromosome is present in the genome
chromosome-sizes file. This removes unplaced scaffolds and patches
that bedtools would otherwise reject.

Usage:
    python filter_chromosomes.py <tss_raw.bed> <genome.sizes> <tss_filtered.bed>
"""

def load_valid_chroms(genome_path):
    valid = set()
    with open(genome_path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            chrom = line.split("\t")[0]
            valid.add(chrom)
    return valid

def filter_bed(input_bed, genome_path, output_bed):
    valid_chroms = load_valid_chroms(genome_path)

    kept    = 0
    dropped = 0

    with open(input_bed) as fh, open(output_bed, "w") as out:
        for line in fh:
            chrom = line.split("\t")[0]
            if chrom in valid_chroms:
                out.write(line)
                kept += 1
            else:
                dropped += 1

    print(f"Valid chromosomes in genome : {len(valid_chroms)}")
    print(f"Records kept    : {kept}")
    print(f"Records dropped : {dropped}")
    print(f"Output          : {output_bed}")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python filter_chromosomes.py <tss_raw.bed> <genome.sizes> <tss_filtered.bed>")
        sys.exit(1)

    input_bed   = sys.argv[1]
    genome_file = sys.argv[2]
    output_bed  = sys.argv[3]

    for path in (input_bed, genome_file):
        if not os.path.isfile(path):
            print(f"Error: file not found — {path}")
            sys.exit(1)

    filter_bed(input_bed, genome_file, output_bed)
