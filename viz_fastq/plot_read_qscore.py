import matplotlib.pyplot as plt


# Plot Read Q-score Distribution

def calculate_qscore_distribution(qscores, bin_width=1, counts=None):

    if counts is None:
        counts = {}

    bin_index = int(qscores // bin_width)
    bin_start = bin_index * bin_width

    counts[bin_start] = counts.get(bin_start, 0) + 1

    return counts


def plot_qscore_distribution(qscore_counts, bin_width=1):

    if not qscore_counts:
        raise ValueError("No Q-score data to plot.")

    # Sort bins and include missing bins
    min_bin = min(qscore_counts.keys())
    max_bin = max(qscore_counts.keys())

    bin_starts = [
        i * bin_width
        for i in range(
            int(min_bin // bin_width),
            int(max_bin // bin_width) + 1
        )
    ]

    counts = [qscore_counts.get(start, 0) for start in bin_starts]

    # Create categorical labels
    # bin_labels = [
    #     f"{start:g}–{start + bin_width:g}"
    #     for start in bin_starts
    # ]

    bin_labels = [
            f"{start - 1:g}<=Q<{start + bin_width - 1:g}"
            for start in bin_starts
        ]

    bin_labels = [
        f"{start:g}"
        for start in bin_starts
    ]

    fig, ax = plt.subplots(figsize=(12, 6))

    bars = ax.bar(
        bin_labels,
        counts,
        color="#2668af",
        edgecolor="white",
        linewidth=0.8,
        width=0.7
    )

    # Add count labels
    ax.bar_label(
        bars,
        labels=[f"{count:,}" if count > 0 else "" for count in counts],
        padding=4,
        fontsize=10,
        fontweight="bold"
    )

    ax.set_title(
        "Mean Read Q-score Distribution",
        fontsize=18,
        fontweight="bold",
        loc="left",
        pad=20
    )

    ax.set_xlabel("Mean read Q-score", fontsize=12)
    ax.set_ylabel("Number of reads", fontsize=12)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)

    ax.grid(axis="y", linestyle="--", alpha=0.25)
    ax.set_axisbelow(True)

    ax.tick_params(axis="both", length=0, labelsize=10)
    plt.xticks(rotation=0, ha="right")

    ax.set_ylim(0, max(counts) * 1.15)

    plt.tight_layout()
    plt.show()



if __name__ == '__main__':
    score_counts = {}
    read_scores = [1,2,3,4,5,6,7,8,8.8,8.5,9,10,10.5,11]
    for score in read_scores:
        length_counts = calculate_qscore_distribution(score, bin_width=1, counts=score_counts)
    print(score_counts)

    plot_qscore_distribution(score_counts, bin_width=1)

