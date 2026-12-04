import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
 
 
def plot_barcode_violin(df, outdir):
    sns.set_theme(style="whitegrid")
 
    # Prepare data
    data = df.dropna(subset=["seq_len", "mean_qual"]).copy()
    data = data[(data["seq_len"] > 0) & np.isfinite(data["mean_qual"])]
    data["barcode"] = data["barcode"].fillna("unclassified")
 
    if data.empty:
        raise ValueError("No valid reads to plot.")
 
    # Order: All Reads first, barcodes sorted, "unclassified" last
    barcodes = sorted(b for b in data["barcode"].unique() if b != "unclassified")
    if "unclassified" in data["barcode"].values:
        barcodes.append("unclassified")
    order = ["All Reads"] + barcodes
 
    # Add a copy of every read labelled "All Reads"
    combined = pd.concat([data.assign(barcode="All Reads"), data], ignore_index=True)
 
    fig, axes = plt.subplots(2, 1, figsize=(max(8, 0.6 * len(order) + 3), 10), sharex=True,
                             layout="constrained")
 
    # Read length per barcode (log scale, like NanoComp)
    sns.violinplot(data=combined, x="barcode", y="seq_len", order=order,
                   log_scale=True, cut=0, inner="quartile",
                   color="#5B8DB8", ax=axes[0])
    axes[0].set(xlabel="", ylabel="Read Length (bp, log scale)", title="Read Length")
 
    # Mean read quality per barcode
    sns.violinplot(data=combined, x="barcode", y="mean_qual", order=order,
                   cut=0, inner="quartile",
                   color="#0F766E", ax=axes[1])
    axes[1].set(xlabel="", ylabel="Mean Read Quality (Phred Score)", title="Mean Read Quality")
 
    # Barcode names with number of reads underneath
    counts = combined["barcode"].value_counts()
    axes[1].set_xticks(range(len(order)), labels=[f"{b}\n(n={counts[b]:,})" for b in order])
    if len(order) > 8:
        axes[1].tick_params(axis="x", rotation=45)
 
    for ax in axes:
        ax.grid(axis="x", visible=False)
        sns.despine(ax=ax)
 
    fig.suptitle("Read Length and Quality per Barcode", fontsize=16, fontweight="bold")
 
    # Save figure
    os.makedirs(outdir, exist_ok=True)
    fig_file = os.path.join(outdir, "barcode_violin.png")
 
    fig.savefig(fig_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return fig_file