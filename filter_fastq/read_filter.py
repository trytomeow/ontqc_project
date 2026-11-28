import math
import sys
from pathlib import Path
from Bio import SeqIO

from read_fastq.utils import open_fastq, read_fastq

# Mean quality of one read
def mean_quality(record):
    # Change Q into an error probability: P = 10^(-Q/10)
    # Reason to change Q to P, e.g. (Q10 + Q20)/2 != Q15
    p_errors = [10 ** (-q / 10) for q in record.letter_annotations["phred_quality"]]

    # If empty read
    if len(p_errors) == 0:
        return 0

    # Average the p_errors, then change back into Q
    return -10 * math.log10(sum(p_errors) / len(p_errors))

# Decide for one read
def pass_filter(record, min_len=-1, max_len=-1, min_q=-1, max_q=-1):
    # len() of a SeqRecord = number of bases
    length = len(record)

    # If too short or too long, remove it
    if (min_len >= 0 and length < min_len) or (max_len >= 0 and length > max_len):
        return False

    # No quality cut-off, Keep it
    if min_q < 0 and max_q < 0:
        return True

    # Quality too low or not below max, remove it
    q = mean_quality(record)
    if (min_q >= 0 and q < min_q) or (max_q >= 0 and q >= max_q):
        return False

    #  Passed everything, keep it
    return True

# Main filter
def filter_fastq(records, out_file, min_len=-1, max_len=-1, min_q=-1, max_q=-1):
    # Keep only passing reads
    kept = (rec for rec in records if pass_filter(rec, min_len, max_len, min_q, max_q))

    # Open the output
    with open_fastq(out_file, "wt") as handle:
        return SeqIO.write(kept, handle, "fastq")


# Filter options
def add_filter_arguments(parser):
    # Input / Output files
    parser.add_argument("-i", "--input", type=str, required=True,
                        help="Input FASTQ")
    parser.add_argument("-o", "--output", type=str, required=True,
                        help="Output FASTQ")

    # Cut-offs
    parser.add_argument("-m", "--min-len", type=int, default=-1, help="Minimum read length")
    parser.add_argument("-M", "--max-len", type=int, default=-1, help="Maximum read length")
    parser.add_argument("-Q", "--min-qual", type=float, default=-1, help="Minimum mean quality")
    parser.add_argument("-R", "--max-qual", type=float, default=-1, 
                        help="Keep reads with mean quality below this")

    # Allow overwriting the output
    parser.add_argument("-f", "--force", action='store_true',
                        help="Overwrite the output file if it exists")

    return parser

# Run the filter with parsed args
def run_filter(args):
    out_path = Path(args.output)

    # Check the input
    if Path(args.input).resolve() == out_path.resolve():
        print("ERROR: output must be a different file from input")
        return
    if out_path.exists() and not args.force:
        print(f"WARNING: {out_path} already exists (use -f / --force to overwrite)")
        return
    if args.max_len >= 0 and args.min_len > args.max_len:
        print("ERROR: --min-len is larger than --max-len")
        return
    if args.max_qual >= 0 and args.min_qual >= args.max_qual:
        print("ERROR: --min-qual must be smaller than --max-qual")
        return
    # Create the output folder if needed
    out_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        # Read with reader, filter, and write
        n_kept = filter_fastq(read_fastq(args.input), out_path, 
                              args.min_len, args.max_len, args.min_qual, args.max_qual)
    except (FileNotFoundError, ValueError) as err:
        # Bad input
        print(f"ERROR: {err}")
        out_path.unlink(missing_ok=True)
    else:
        print(f"Kept {n_kept} reads -> {out_path}")
        if n_kept == 0:
            print("WARNING: no reads passed the filter")

def main():
    from argparse import ArgumentParser
    parser = ArgumentParser(prog='filter_fastq', description='Filter FASTQ reads by length and mean quality')
    add_filter_arguments(parser)
    run_filter(parser.parse_args())

if __name__ == "__main__":
    main()