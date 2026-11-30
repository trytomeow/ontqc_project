def calculate_gc_per_read(seq):
    if len(seq) == 0:
        return 0.0
    seq = seq.lower()
    gc_count = seq.count("g") + seq.count("c")
    gc_content = (gc_count / len(seq)) * 100
    return gc_content

if __name__ == "__main__":
    seq = "ATGGCGTGGT"
    print(f"GC content: {calculate_gc_per_read(seq):.2f}%")