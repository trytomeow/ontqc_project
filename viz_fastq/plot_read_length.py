import math
import os
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from stat_dev.combine_stats.read_stats import calculate_n50_l50


def plot_read_length_distribution(df, outdir):
    sns.set_theme(style="whitegrid")

    # Prepare data
    data = df.dropna(subset=["seq_len"]).copy()
    data = data[data["seq_len"] > 0]
    data["barcode"] = data["barcode"].fillna("unclassified")

    if data.empty:
        raise ValueError("No valid read lengths to plot.")

    # Group all reads and individual barcodes
    groups = [("All Reads", data)] + list(data.groupby("barcode"))

    # Create subplot layout
    nrows = 1 + math.ceil((len(groups) - 1) / 2)
    fig = plt.figure(figsize=(13, 4 * nrows))
    gs = fig.add_gridspec(nrows, 2, hspace=0.45, wspace=0.25)

    # Common histogram bins
    bins = np.linspace(0, data["seq_len"].max(), 81)

    for i, (name, group) in enumerate(groups):

        # First row spans both columns
        if i == 0:
            ax = fig.add_subplot(gs[0, :])
        else:
            row = 1 + (i - 1) // 2
            col = (i - 1) % 2
            ax = fig.add_subplot(gs[row, col])

        # Histogram
        lengths = group["seq_len"]

        sns.histplot(
            lengths,
            bins=bins,
            color="#5B8DB8",
            edgecolor="white",
            alpha=0.85,
            ax=ax
        )

        # Calculate statistics
        n50, l50 = calculate_n50_l50(lengths)

        stats = {
            "Mean": (lengths.mean(), "#9D4EDD", "--"),
            "Median": (lengths.median(), "#D97706", "--"),
            "N50": (n50, "#0F766E", "-.")
        }

        # Add reference lines
        for label, (value, color, style) in stats.items():
            ax.axvline(
                value,
                color=color,
                linestyle=style,
                linewidth=2,
                label=f"{label}: {value:,.0f} bp"
            )

        # Labels
        ax.set(
            title=f"{name} (n={len(group):,})",
            xlabel="Read Length (bp)",
            ylabel="Number of Reads"
        )

        # Styling
        ax.ticklabel_format(style="plain", axis="x")
        ax.grid(axis="y", alpha=0.2)
        ax.grid(axis="x", visible=False)
        ax.set_axisbelow(True)

        ax.legend(
            loc="upper right",
            fontsize=9,
            frameon=True,
            fancybox=True,
            facecolor="white",
            edgecolor="#D1D5DB"
        )

        sns.despine(ax=ax)

    # Main title and spacing
    fig.suptitle(
        "Read Length Distribution",
        fontsize=16,
        fontweight="bold",
        y=0.98
    )

    fig.subplots_adjust(
        top=0.88,
        bottom=0.07,
        left=0.08,
        right=0.97
    )

    # Save figure
    os.makedirs(outdir, exist_ok=True)
    fig_file = os.path.join(outdir, "read_length_distribution.png")

    fig.savefig(fig_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
