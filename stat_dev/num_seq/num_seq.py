def count_sequences(reads):
    count = 0
    for read in reads:
        count += 1
    return count

if __name__ == "__main__":
    sam_read = ["ATGGC", "GCTTA", "TTACG"]
    print("Number of sequences: ", count_sequences(sam_read))

    