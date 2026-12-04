import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
 
 
# Clean one read table (same rules as the other plots)
def _prepare(df):
    data = df.dropna(subset=["seq_len"]).copy()
    data = data[data["seq_len"] > 0]
    data["barcode"] = data["barcode"].fillna("unclassified")
    return data
 
 
def plot_before_after(before_df, after_df, outdir, cutoff_label=None):
    sns.set_theme(style="whitegrid")
 
    # Prepare data
    before = _prepare(before_df)
    after = _prepare(after_df)
 
    if before.empty:
        raise ValueError("No valid reads before filtering.")
 
    stages = ["Before filter", "After filter"]
    palette = {"Before filter": "#9CA3AF", "After filter": "#5B8DB8"}
    both = pd.concat([before.assign(stage=stages[0]), after.assign(stage=stages[1])],
                     ignore_index=True)
 
    # Layout: 2 histograms on top, % kept per barcode below
    fig = plt.figure(figsize=(13, 10), layout="constrained")
    gs = fig.add_gridspec(2, 2)
    ax_len = fig.add_subplot(gs[0, 0])
    ax_q = fig.add_subplot(gs[0, 1])
    ax_bar = fig.add_subplot(gs[1, :])
 
    # 1. Read length, before vs after (log bins from the raw data)
    len_bins = np.logspace(np.log10(before["seq_len"].min()),
                           np.log10(before["seq_len"].max()), 61)
    sns.histplot(data=both, x="seq_len", hue="stage", hue_order=stages, palette=palette,
                 bins=len_bins, element="step", alpha=0.35, ax=ax_len)
    ax_len.set_xscale("log")
    sns.move_legend(ax_len, "upper right", title=None)
    ax_len.set(title="Read Length", xlabel="Read Length (bp, log scale)", ylabel="Number of Reads")
 
    # 2. Mean read quality, before vs after
    q_data = both.dropna(subset=["mean_qual"])
    q_data = q_data[np.isfinite(q_data["mean_qual"])]
    q_bins = np.histogram_bin_edges(q_data.loc[q_data["stage"] == stages[0], "mean_qual"], bins=60)
    sns.histplot(data=q_data, x="mean_qual", hue="stage", hue_order=stages, palette=palette,
                 bins=q_bins, element="step", alpha=0.35, ax=ax_q)
    sns.move_legend(ax_q, "upper right", title=None)
    ax_q.set(title="Mean Read Quality", xlabel="Mean Read Quality (Phred Score)",
             ylabel="Number of Reads")
 
    # 3. % of reads and % of bases kept, for all reads and each barcode
    barcodes = sorted(b for b in before["barcode"].unique() if b != "unclassified")
    if "unclassified" in before["barcode"].values:
        barcodes.append("unclassified")
    order = ["All Reads"] + barcodes
 
    rows = []
    for name in order:
        b = before if name == "All Reads" else before[before["barcode"] == name]
        a = after if name == "All Reads" else after[after["barcode"] == name]
        rows.append({"barcode": name, "measure": "Reads",
                     "pct": len(a) / len(b) * 100})
        rows.append({"barcode": name, "measure": "Bases",
                     "pct": a["seq_len"].sum() / b["seq_len"].sum() * 100})
    kept = pd.DataFrame(rows)
 
    sns.barplot(data=kept, x="barcode", y="pct", hue="measure", order=order,
                palette={"Reads": "#5B8DB8", "Bases": "#0F766E"}, ax=ax_bar)
    for container in ax_bar.containers:
        ax_bar.bar_label(container, fmt="%.0f%%", fontsize=8, padding=2)
    sns.move_legend(ax_bar, "upper right", title=None)
    ax_bar.set(title="Kept after Filtering", xlabel="", ylabel="% Kept", ylim=(0, 112))
    if len(order) > 8:
        ax_bar.tick_params(axis="x", rotation=45)
 
    # Styling
    for ax in (ax_len, ax_q, ax_bar):
        ax.grid(axis="x", visible=False)
        sns.despine(ax=ax)
 
    # Main title: totals (+ the cut-offs used, if given)
    title = (f"Before vs After Filtering: kept {len(after):,} / {len(before):,} reads "
             f"({len(after) / len(before) * 100:.1f}%)")
    if cutoff_label:
        title += f"  [{cutoff_label}]"
    fig.suptitle(title, fontsize=15, fontweight="bold")
 
    # Save figure
    os.makedirs(outdir, exist_ok=True)
    fig_file = os.path.join(outdir, "before_after_filter.png")
 
    fig.savefig(fig_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return fig_file