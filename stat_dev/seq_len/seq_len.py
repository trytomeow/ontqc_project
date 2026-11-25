import sys
from read_fastq.utils import read_fastq


def calculate_length_stats(fastq_file):
    count = 0
    total_len = 0
    min_val = None
    max_val = None

    for read in read_fastq(fastq_file):
        length = len(read.seq)
        count += 1
        total_len += length
        if min_val is None or length < min_val:
            min_val = length
        if max_val is None or length > max_val:
            max_val = length

    return {
        "sum_len": total_len,
        "min_len": min_val,
        "avg_len": total_len / count,
        "max_len": max_val,
    }

try:
    fastq_file = sys.argv[1]
    stats = calculate_length_stats(fastq_file)
    print(f"sum_len: {stats['sum_len']}")
    print(f"min_len: {stats['min_len']}")
    print(f"avg_len: {stats['avg_len']:.2f}")
    print(f"max_len: {stats['max_len']}")
except IndexError:
    print("Usage: python -m stat_dev.seq_len.seq_len <fastq_file>")
except (FileNotFoundError, ValueError, ZeroDivisionError) as err:
    print(f"Error: {err}")