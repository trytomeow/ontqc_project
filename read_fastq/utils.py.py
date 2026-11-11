
import gzip
from Bio import SeqIO


def read_fastq(filepath):
    """
    Read FASTQ files using Biopython.

    Supports:
        - .fastq
        - .fq
        - .fastq.gz
        - .fq.gz

    Parameters
    ----------
    filepath : str or Path
        Path to FASTQ file.

    Yields
    ------
    Bio.SeqRecord.SeqRecord
        One FASTQ read at a time.
    """
    opener = gzip.open if str(filepath).endswith(".gz") else open

    with opener(filepath, "rt") as handle:
        yield from SeqIO.parse(handle, "fastq")
