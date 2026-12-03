import os
import math
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns


def plot_read_quality_distribution(df, summary_df, outdir):
    sns.set_theme(style="whitegrid")

    # Prepare data
    data = df.dropna(subset=["mean_qual"]).copy()
    data = data[np.isfinite(data["mean_qual"])]
    data["barcode"] = data["barcode"].fillna("unclassified")

    if data.empty:
        raise ValueError("No valid read quality scores.")

    summary = summary_df.set_index("barcode")
    barcodes = sorted(data["barcode"].unique())

    # Group all reads and individual barcodes
    groups = [("all", data)] + [
        (barcode, group)
        for barcode, group in data.groupby("barcode")
    ]

    # Create subplot layout
    nrows = 1 + math.ceil(len(barcodes) / 2)
    fig = plt.figure(figsize=(13, 4 * nrows))
    gs = fig.add_gridspec(nrows, 2, hspace=0.45, wspace=0.25)

    # Common histogram bins
    bins = np.histogram_bin_edges(data["mean_qual"], bins=80)

    for i, (barcode, group) in enumerate(groups):

        # First row spans both columns
        if i == 0:
            ax = fig.add_subplot(gs[0, :])
        else:
            row = 1 + (i - 1) // 2
            col = (i - 1) % 2
            ax = fig.add_subplot(gs[row, col])

        # Histogram
        sns.histplot(
            data=group,
            x="mean_qual",
            bins=bins,
            color="#5B8DB8",
            edgecolor="white",
            alpha=0.85,
            ax=ax
        )

        # AvgQual from summary table
        avg_qual = summary.loc[barcode, "AvgQual"]

        ax.axvline(
            avg_qual,
            color="#9D4EDD",
            linestyle="--",
            linewidth=2,
            label=f"AvgQual: Q{avg_qual:.2f}"
        )

        # Labels
        title = "All Reads" if barcode == "all" else barcode

        ax.set(
            title=f"{title} (n={len(group):,})",
            xlabel="Mean Read Quality (Phred Score)",
            ylabel="Number of Reads"
        )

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
        "Mean Read Quality Distribution",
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
    fig_file = os.path.join(outdir, "read_quality_distribution.png")

    fig.savefig(fig_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
