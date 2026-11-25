import sys
from read_fastq.utils import read_fastq


def calculate_gc(fastq_file):
    gc_count = 0
    total_bases = 0
    for read in read_fastq(fastq_file):
        seq = read.seq.lower()
        gc_count += seq.count("g") + seq.count("c")
        total_bases += len(seq)
    return (gc_count / total_bases) * 100


try:
    fastq_file = sys.argv[1]
    gc_percent = calculate_gc(fastq_file)
    print(f"GC content: {gc_percent:.2f}%")
except IndexError:
    print("Usage: python -m stat_dev.gc_content.gc_content <fastq_file>")
except (FileNotFoundError, ValueError, ZeroDivisionError) as err:
    print(f"Error: {err}")