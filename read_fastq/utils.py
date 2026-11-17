
from pathlib import Path
import gzip
from Bio import SeqIO
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from Bio.SeqRecord import SeqRecord


def is_gzip(filepath):
    """Check whether the file is gzip-compressed."""
    return Path(filepath).suffix == ".gz"


def check_file_exists(filepath):
    """Check whether the input file exists."""
    return Path(filepath).is_file()


def check_file_empty(filepath):
    """Check whether the file is empty (0 bytes)."""
    filepath = Path(filepath)

    if not check_file_exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    return filepath.stat().st_size == 0


def check_file_extension(filepath):
    """Check whether the file has a supported FASTQ extension."""
    filepath = Path(filepath)

    valid_extensions = (".fastq", ".fq", ".fastq.gz", ".fq.gz")

    return filepath.name.endswith(valid_extensions)


def open_fastq(filepath, mode="rt"):
    """Open compressed or uncompressed FASTQ files."""
    filepath = Path(filepath)

    if is_gzip(filepath):
        return gzip.open(filepath, mode)

    return open(filepath, mode)


def read_fastq(filepath):
    """Yield FASTQ records one at a time."""
    filepath = Path(filepath)

    if not check_file_exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    if not check_file_extension(filepath):
        raise ValueError(f"Unsupported FASTQ extension: {filepath} (support: '.fq', '.fastq', '.fq.gz', '.fastq.gz')")

    if check_file_empty(filepath):
        raise ValueError(f"FASTQ file is empty: {filepath}")

    with open_fastq(filepath, "rt") as handle:
        yield from SeqIO.parse(handle, "fastq")

