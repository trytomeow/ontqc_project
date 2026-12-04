import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import seaborn as sns
 
 
def plot_length_vs_quality(df, outdir, min_len=None, min_q=None):
    sns.set_theme(style="whitegrid")
 
    # Prepare data: each read needs both a length and a quality
    data = df.dropna(subset=["seq_len", "mean_qual"]).copy()
    data = data[(data["seq_len"] > 0) & np.isfinite(data["mean_qual"])]
 
    if data.empty:
        raise ValueError("No reads with both length and quality to plot.")
 
    fig, ax = plt.subplots(figsize=(10, 7), layout="constrained")
 
    # Hexbin: colour of each hexagon = number of reads with that length and quality
    # (dots would overlap when there are many reads)
    hb = ax.hexbin(
        data["seq_len"],
        data["mean_qual"],
        gridsize=60,
        xscale="log",
        bins="log",
        cmap="Blues",
        mincnt=1,
        linewidths=0.2
    )
    cbar = fig.colorbar(hb, ax=ax, label="Number of Reads (log scale)")
    cbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    cbar.ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
 
    # Cut-off lines, same rule as the filter: None or negative = no cut-off
    use_len = min_len is not None and min_len > 0
    use_q = min_q is not None and min_q >= 0
 
    if use_len:
        ax.axvline(min_len, color="#D97706", linestyle="--", linewidth=2,
                   label=f"Min length: {min_len:,} bp")
    if use_q:
        ax.axhline(min_q, color="#9D4EDD", linestyle="--", linewidth=2,
                   label=f"Min quality: Q{min_q:g}")
 
    # Count the reads that would pass these cut-offs
    title = f"All Reads (n={len(data):,})"
    if use_len or use_q:
        keep = np.ones(len(data), dtype=bool)
        if use_len:
            keep &= data["seq_len"].to_numpy() >= min_len
        if use_q:
            keep &= data["mean_qual"].to_numpy() >= min_q
        title += f" · pass cut-offs: {keep.sum():,} ({keep.mean() * 100:.1f}%)"
 
        ax.legend(loc="lower left", fontsize=9, frameon=True, facecolor="white",
                  edgecolor="#D1D5DB")
 
    # Labels
    ax.set(
        title=title,
        xlabel="Read Length (bp, log scale)",
        ylabel="Mean Read Quality (Phred Score)"
    )
    ax.grid(alpha=0.2)
    sns.despine(ax=ax)
 
    fig.suptitle("Read Length vs Mean Read Quality", fontsize=16, fontweight="bold")
 
    # Save figure
    os.makedirs(outdir, exist_ok=True)
    fig_file = os.path.join(outdir, "length_vs_quality.png")
 
    fig.savefig(fig_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return fig_file