from Bio import SeqIO

from read_fastq.utils import open_fastq
from stat_dev.avg_qual.avg_qual import mean_quality
from preprocessing.barcode import extract_barcode


def pass_filter(record, min_len=-1, max_len=-1, min_q=-1, max_q=-1, barcode=None):
    """Check whether a read passes barcode, length, and quality filters."""

    # Filter by barcode only if specified
    if barcode is not None:
        if extract_barcode(record.id, record.description) != barcode:
            return False

    length = len(record)

    # Filter by read length
    if (min_len >= 0 and length < min_len) or \
       (max_len >= 0 and length > max_len):
        return False

    # Skip quality calculation if no quality filters
    if min_q < 0 and max_q < 0:
        return True

    # Filter by mean quality
    q = mean_quality(record)

    if (min_q >= 0 and q < min_q) or \
       (max_q >= 0 and q >= max_q):
        return False

    return True


def filter_fastq(records, out_file, min_len=-1, max_len=-1,
                 min_q=-1, max_q=-1, barcode=None):
    """Filter FASTQ reads and write passing reads to an output file."""

    kept = (
        rec for rec in records
        if pass_filter(rec, min_len, max_len, min_q, max_q, barcode)
    )

    with open_fastq(out_file, "wt") as handle:
        n_kept = SeqIO.write(kept, handle, "fastq")

    return n_kept