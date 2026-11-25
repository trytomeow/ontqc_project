import sys
from read_fastq.utils import read_fastq


def count_sequences(fastq_file):
    count = 0
    for read in read_fastq(fastq_file):
        count += 1
    return count


try:
    fastq_file = sys.argv[1]
    total = count_sequences(fastq_file)
    print(f"Number of sequences: {total}")
except IndexError:
    print("Usage: PYTHONPATH=. python stat/num_seq/num_seq.py <fastq_file>")
except (FileNotFoundError, ValueError) as err:
    print(f"Error: {err}")