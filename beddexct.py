#!/usr/bin/env python3
"""
beddexct.py — Filter ENCODE SCREEN cCRE BED files by multiple criteria.
 
Expected columns (0-indexed), standard SCREEN cCRE BED format:
  0 chrom
  1 start
  2 end
  3 rdhs_id
  4 score
  5 strand
  6 thickStart
  7 thickEnd
  8 itemRgb
  9 ccre_class      (e.g. Low-DNase, dELS, CA-TF, CA-CTCF, pELS, PLS, CA-H3K4me3, CA-only)
  10 group          (e.g. All-data/Full-classification)
 
  Arguments:
  input                 Input BED file, or '-' to read from stdin
  -o, --output          Output BED file (default: stdout)
 
  -c, --classes         Keep only these cCRE classes (column 10), space-separated
                         e.g. -c PLS pELS dELS
  -x, --exclude-classes Exclude these cCRE classes (column 10), space-separated
                         Same case-insensitive matching and typo warnings as -c
 
  --chrom               Keep only these chromosomes, space-separated
                         e.g. --chrom chr1 chr2 chrX
                         Case-insensitive; unrecognized classes print a warning
 
  --id                  Keep only these exact accession IDs (column 4), space-separated
  --ids-file            File with one accession ID per line to keep (column 4, exact match)

 
  --min-width           Minimum element width in bp, inclusive (end - start)
  --max-width           Maximum element width in bp, inclusive (end - start)
 
  --region              Keep only entries overlapping chrom:start-end
                         e.g. --region chr1:1000000-2000000
 
  --fields              Comma-separated 1-based column numbers to write to output
                         (default: all columns, unchanged)
                         e.g. --fields 1,2,3,4,10
 
  --summary             Print class distribution (column 10) of the filtered
                         result to stderr; does not affect the output file
 
Notes:
  - All filters combine with AND logic (an entry must pass every filter given).
  - Column numbers in --fields are 1-based to match common BED column references.

Examples:
  # Keep only PLS and pELS elements
  ./beddexct.py in.bed -c PLS pELS -o out.bed
 
  # Exclude Low-DNase, restrict to chr1 and chr2
  ./beddexct.py in.bed -x Low-DNase --chrom chr1 chr2 -o out.bed
 
  # Restrict to a genomic region
  ./beddexct.py in.bed --region chr1:1000000-2000000 -o out.bed
 
  # Keep only specific accession IDs
  ./beddexct.py in.bed --id EH38E2776516 EH38E2776517 -o out.bed
  ./beddexct.py in.bed --ids-file my_ids.txt -o out.bed
 
  # Output only chrom/start/end/id/class columns
  ./beddexct.py in.bed -c PLS --fields 1,2,3,4,10 -o out.bed
 
  # Just print counts per class after filtering, don't write a file
  ./beddexct.py in.bed -c PLS pELS dELS --summary
"""

import argparse
import sys
import difflib
from collections import Counter

KNOWN_CLASSES = [
    "Low-DNase", "dELS", "CA-TF", "CA-CTCF", "pELS", "PLS", "CA-H3K4me3", "CA-only"
]


def parse_args():
    p = argparse.ArgumentParser(description="Filter ENCODE SCREEN BED files by multiple criteria.",
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__,
    )
    p.add_argument("input", help="Input BED file (use '-' for stdin)")
    p.add_argument("-o", "--output", help="Output BED file (default: stdout)", default="-")

    p.add_argument("-c", "--classes", nargs="+", metavar="CLASS", help="Keep only these cCRE classes (e.g. Low-DNase, dELS, CA-TF, CA-CTCF, pELS, PLS, CA-H3K4me3, CA-only)")

    p.add_argument("-x", "--exclude-classes", nargs="+", metavar="CLASS", help="Exclude these cCRE classes")

    p.add_argument("--chrom", nargs="+", metavar="CHROM", help="Keep only these chromosomes (e.g. chr1, chr2, chrX)")

    p.add_argument("--id", nargs="+", metavar="ACCESSION", help="Keep only these cCREaccession IDs (column 4), e.g. EH38E2776516")

    p.add_argument("--ids-file", metavar="FILE", help="File containing cCRE accession IDs to keep (one per line)")

    p.add_argument("--field", metavar="1,2,3,4,10", help="Comma-separated list of 0-indexed columns to output (default: all columns)")

    p.add_argument("--min-width", type=int, metavar="N", help="Keep only cCREs with width >= N bp")

    p.add_argument("--max-width", type=int, metavar="N", help="Keep only cCREs with width <= N bp")

    p.add_argument("--region", metavar="CHROM:START-END", help="Keep only cCREs in this genomic region (e.g. chr1:1000000-2000000)")

    p.add_argument("--summary", action="store_true", help="Print counts per class after filtering, don't write a file")

    return p.parse_args()

def parse_region(region_str):
    """Parse a genomic region string like 'chr1:1000-2000' into (chrom, start, end)."""
    try:
        chrom, coords = region_str.split(":")
        start, end = coords.split("-")
        return chrom, int(start), int(end)
    except ValueError:
        raise ValueError(f"Invalid region format: {region_str}. Expected format: CHROM:START-END")
    
def normalize_classes(classes, flag_name):
    """Lowercase user-given classes for case-insensitive matching, and warn
    (with a 'did you mean?' suggestion) about any that don't match a known
    SCREEN cCRE class — likely a typo or caps mismatch."""
    if not classes:
        return None
    known_lower = {c.lower() for c in KNOWN_CLASSES}
    normalized = set()
    for c in classes:
        cl = c.lower()
        normalized.add(cl)
        if cl not in known_lower:
            suggestion = difflib.get_close_matches(c, KNOWN_CLASSES, n=1)
            hint = f" — did you mean '{suggestion[0]}'?" if suggestion else ""
            print(f"Warning: '{c}' given to {flag_name} is not a recognized "
                  f"cCRE class{hint}", file=sys.stderr)
    return normalized

def passes_filters(fields, args, region, id_set, keep_classes, drop_classes):
    """Check if a BED line (split into fields) passes the filtering criteria specified in args."""
    chrom, start, end = fields[0], int(fields[1]), int(fields[2])
    ccre_class = fields[9] if len(fields) > 9 else None
    ccre_class_lower = ccre_class.lower() if ccre_class is not None else None
    accession = fields[3] if len(fields) > 3 else None
    width = end - start

    if keep_classes and ccre_class_lower not in keep_classes:
        return False
    if drop_classes and ccre_class_lower in drop_classes:
        return False
    if args.chrom and chrom not in args.chrom:
        return False
    if id_set and accession not in id_set:
        return False
    if args.min_width is not None and width < args.min_width:
        return False
    if args.max_width is not None and width > args.max_width:
        return False
    if region:
        r_chrom, r_start, r_end = region
        if chrom != r_chrom or end <= r_start or start > r_end:
            return False
    return True

def build_id_set(args):
    """Build a set of accession IDs to keep based on command-line arguments and optional file input."""
    ids = set(args.id) if args.id else set()
    if args.ids_file:
        with open(args.ids_file) as f:
            ids.update(line.strip() for line in f if line.strip())
    return ids

def parse_field_specs(spec):
    """Parse a comma-separated list of field indices."""
    if not spec:
        return None
    try:
        return [int(x) -1 for x in spec.split(",")]
    except ValueError:
        sys.exit(f"Invalid field specification: {spec}. Must be a comma-separated list of integers.")

def main():
    args = parse_args()
    region = parse_region(args.region) if args.region else None
    id_set = build_id_set(args)
    field_indices = parse_field_specs(args.field)
    keep_classes = normalize_classes(args.classes, "-c/--classes")
    drop_classes = normalize_classes(args.exclude_classes, "-x/--exclude-classes")

    infile = sys.stdin if args.input == "-" else open(args.input)
    outfile = open(args.output, "w") if args.output != "-" else sys.stdout

    class_counts = Counter()
    total_in = 0
    total_out = 0

    for lin in infile:
        line = lin.rstrip("\n")
        if not line or line.startswith(("#" , "track", "browser")):
            continue
        fields = line.split("\t")
        total_in += 1

        if passes_filters(fields, args, region, id_set, keep_classes, drop_classes):
            total_out += 1
            if args.summary and len(fields) > 9:
                class_counts[fields[9]] += 1

            if field_indices:
                out_fields = [fields[i] if i < len(fields) else "" for i in field_indices]

                outfile.write("\t".join(out_fields) + "\n")
            else:
                outfile.write(line + "\n")

    if args.input != "-":
        infile.close()
    if args.output != "-":
        outfile.close()

    print(f"Kept [´{total_out}´] out of [´{total_in}´] lines.", file=sys.stderr)
    if args.summary:
        print("\nCounts per class after filtering:", file=sys.stderr)
        for cls, n in class_counts.most_common():
            print(f"{cls}: {n}", file=sys.stderr)

if __name__ == "__main__":
    main()