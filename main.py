import argparse
from pathlib import Path
from argparse import ArgumentParser

from read_fastq.utils import read_fastq
from filter_fastq.read_filter import filter_fastq
from stat_dev.combine_stats.read_stats import *
from stat_dev.stat_filter.stat_filter import *
from viz_fastq.plot_read_length import *
from viz_fastq.plot_read_qscore import *
from viz_fastq.plot_barcode_counts import *
from viz_fastq.plot_barcode_violoin import *
from viz_fastq.plot_before_after import *
from viz_fastq.plot_length_vs_quality import *


def argparserLocal():
    from argparse import ArgumentParser
    '''Argument parser for the commands'''
    parser = ArgumentParser(prog='ontqc', description='A Python package for quality control of Oxford Nanopore sequencing reads, including FASTQ validation, read filtering, statistical analysis, and visualization with barcode-specific support.')

    subparsers = parser.add_subparsers(
        title='commands', description='Please choose command below:',
        dest='command'
    )
    subparsers.required = True

    # stat fastq
    stat_command = subparsers.add_parser('statFastq', help='Calculate read quality statistics from FASTQ files, including barcode-specific analysis.')
    
    stat_command.add_argument("-i", "--input", required=True,
                        help="Input FASTQ")
    stat_command.add_argument("-o", "--output", required=True,
                        help="Output directory")
    stat_command.add_argument("-p", "--per-read", action="store_true",
                        help="Save per-read report")
    stat_command.add_argument("-v", "--visualization", action="store_true",
                        help="Plot graphs of read length and quality score distributions.")

    # filter fastq
    filter_command = subparsers.add_parser('filterFastq', help='Filter FASTQ reads based on user-defined quality control thresholds')

    filter_command.add_argument("-i", "--input", required=True,
                        help="Input FASTQ")
    filter_command.add_argument("-o", "--output", required=True,
                        help="Output FASTQ")
    filter_command.add_argument("-m", "--min-len", type=int, default=-1,
                        help="Minimum read length")
    filter_command.add_argument("-M", "--max-len", type=int, default=-1,
                        help="Maximum read length")
    filter_command.add_argument("-q", "--min-qual", type=float, default=-1,
                        help="Minimum mean quality")
    filter_command.add_argument("-Q", "--max-qual", type=float, default=-1,
                        help="Keep reads with mean quality below this")
    filter_command.add_argument("-b", "--barcode", type=str, default=None,
                            help="Specify the barcode to filter reads by barcode group")
    filter_command.add_argument("-f", "--force", action="store_true",
                        help="Overwrite existing output file")

    # preview
    preview_command = subparsers.add_parser('previewFilterStats', help='Preview read statistics after applying FASTQ filters without generating a filtered file.')
    preview_command.add_argument("-i", "--input", required=True,
                            help="Input FASTQ")
    preview_command.add_argument("-o", "--output", required=True,
                            help="Output directory")
    preview_command.add_argument("-m", "--min-len", type=int, default=None,
                        help="Minimum read length")
    preview_command.add_argument("-M", "--max-len", type=int, default=None,
                        help="Maximum read length")
    preview_command.add_argument("-q", "--min-qual", type=float, default=None,
                        help="Minimum mean quality")
    preview_command.add_argument("-Q", "--max-qual", type=float, default=None,
                        help="Keep reads with mean quality below this")
    preview_command.add_argument("-b", "--barcode", type=str, default=None,
                            help="Specify the barcode to filter reads by barcode group")
    preview_command.add_argument("-p", "--per-read", action="store_true",
                            help="Save per-read report")
    
    return parser


def run_stats(args):
    read_df, summary_df = summarize_dataframe(fastq_file=args.input, outdir=args.output, per_read=args.per_read)

    if args.visualization:
        plot_read_length_distribution(df=read_df, outdir=args.output)
        plot_read_quality_distribution(df=read_df, summary_df=summary_df, outdir=args.output)
        plot_barcode_counts(df=read_df, outdir=args.output)
        plot_barcode_violin(df=read_df, outdir=args.output)

    print(f"Save output to: {args.output}")



def run_filter(args):
    out_path = Path(args.output)

    # Validate input and output
    if Path(args.input).resolve() == out_path.resolve():
        print("ERROR: output must be different from input")
        return

    if out_path.exists() and not args.force:
        print(f"WARNING: {out_path} already exists (use -f to overwrite)")
        return

    # Validate filtering parameters
    if args.max_len >= 0 and args.min_len > args.max_len:
        print("ERROR: --min-len is larger than --max-len")
        return

    if args.max_qual >= 0 and args.min_qual >= args.max_qual:
        print("ERROR: --min-qual must be smaller than --max-qual")
        return

    # Create output directory
    out_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        n_kept = filter_fastq(
            records=read_fastq(args.input),
            out_file=out_path,
            min_len=args.min_len,
            max_len=args.max_len,
            min_q=args.min_qual,
            max_q=args.max_qual,
            barcode=args.barcode
        )

    except (FileNotFoundError, ValueError) as err:
        print(f"ERROR: {err}")
        out_path.unlink(missing_ok=True)
        return

    print(f"Kept {n_kept} reads -> {out_path}")

    if n_kept == 0:
        print("WARNING: no reads passed the filter")


# def run_preview(args):
#     read_df, summary_df = summarize_dataframe(fastq_file=args.input, outdir=args.output, per_read=args.per_read)
#     stat_filter_reads(df=read_df, output=args.output, min_len=args.min_len, max_len=args.max_len, min_quality=args.min_qual, max_quality=args.max_qual, barcode=args.barcode)
    
def run_preview(args):
    read_df, summary_df = summarize_dataframe(args.input, args.output, per_read=args.per_read)
    filtered_df, filtered_summary = stat_filter_reads(
        df=read_df, output=args.output,
        min_len=args.min_len, max_len=args.max_len,
        min_quality=args.min_qual, max_quality=args.max_qual,
        barcode=args.barcode,
    )
    if not filtered_summary.empty:
        print(filtered_summary.to_string(index=False))

    plot_before_after(before_df=read_df, after_df=filtered_df, outdir=args.output, cutoff_label=None)
    plot_length_vs_quality(df=read_df, outdir=args.output, min_len=args.min_len, min_q=args.min_qual)

    print(f"Save output to: {args.output}")




def main():
    parser = argparserLocal()
    args = parser.parse_args()

    if args.command == 'statFastq':
        run_stats(args)

    elif args.command == 'filterFastq':
        run_filter(args)

    elif args.command == 'previewFilterStats':
        run_preview(args)

if __name__ == "__main__":
    main()