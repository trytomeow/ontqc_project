import matplotlib.pyplot as plt

# Plot Read Length Distribution

def calculate_length_distribution(read_length, bin_width=500, counts=None):

    if counts is None:
        counts = {}

    bin_index = read_length // bin_width
    bin_start = bin_index * bin_width

    counts[bin_start] = counts.get(bin_start, 0) + 1

    return counts


def plot_length_distribution(length_counts, bin_width=500):

    if not length_counts:
        raise ValueError("No read-length data to plot.")

    # Sort bins and include missing bins
    max_bin = max(length_counts.keys())
    bin_starts = list(range(0, max_bin + bin_width, bin_width))

    counts = [length_counts.get(start, 0) for start in bin_starts]

    # Create categorical labels
    bin_labels = [
        f"{start:,}–{start + bin_width - 1:,}"
        for start in bin_starts
    ]

    # Create figure
    fig, ax = plt.subplots(figsize=(12, 6))

    bars = ax.bar(
        bin_labels,
        counts,
        color="#2668af",
        edgecolor="white",
        linewidth=0.8,
        width=0.7
    )

    # Add count labels above bars
    ax.bar_label(
        bars,
        labels=[f"{count:,}" if count > 0 else "" for count in counts],
        padding=4,
        fontsize=10,
        fontweight="normal"
    )

    # Titles and labels
    ax.set_title(
        "Read Length Distribution",
        fontsize=18,
        fontweight="bold",
        loc="left",
        pad=20
    )
    ax.set_xlabel("Read length (bp)", fontsize=12)
    ax.set_ylabel("Number of reads", fontsize=12)

    # Styling
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)

    ax.grid(axis="y", linestyle="--", alpha=0.25)
    ax.set_axisbelow(True)

    ax.tick_params(axis="both", length=0, labelsize=10)
    plt.xticks(rotation=45, ha="right")

    # Add space above bars for labels
    ax.set_ylim(0, max(counts) * 1.15)

    plt.tight_layout()
    plt.show()



if __name__ == '__main__':
    length_counts = {}
    read_lengths = [100, 200, 450, 500, 600, 750, 1200]
    for read in read_lengths:
        length_counts = calculate_length_distribution(read, bin_width=500, counts=length_counts)
    print(length_counts)

    plot_length_distribution(length_counts, bin_width=500)

