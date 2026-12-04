import os
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import seaborn as sns
 
 
def plot_barcode_counts(df, outdir):
    sns.set_theme(style="whitegrid")
 
    # Prepare data
    data = df.dropna(subset=["seq_len"]).copy()
    data = data[data["seq_len"] > 0]
    data["barcode"] = data["barcode"].fillna("unclassified")
 
    if data.empty:
        raise ValueError("No valid reads to count.")
 
    # Reads and bases per barcode
    per_bc = data.groupby("barcode").agg(
        reads=("seq_len", "size"),
        bases=("seq_len", "sum")
    )
    per_bc["pct_reads"] = per_bc["reads"] / per_bc["reads"].sum() * 100
    per_bc["pct_bases"] = per_bc["bases"] / per_bc["bases"].sum() * 100
 
    # Order: barcodes sorted, "unclassified" last
    order = sorted(b for b in per_bc.index if b != "unclassified")
    if "unclassified" in per_bc.index:
        order.append("unclassified")
    per_bc = per_bc.loc[order].reset_index()
 
    # One panel for reads, one for bases (stacked so many barcodes still fit)
    fig, axes = plt.subplots(2, 1, figsize=(max(8, 0.55 * len(order) + 3), 9), sharex=True,
                             layout="constrained")
    panels = [
        (axes[0], "reads", "pct_reads", "#5B8DB8", "Number of Reads"),
        (axes[1], "bases", "pct_bases", "#0F766E", "Number of Bases")
    ]
 
    for ax, col, pct, color, ylabel in panels:
        sns.barplot(data=per_bc, x="barcode", y=col, order=order, color=color, ax=ax)
 
        # Value and % of total on top of each bar
        labels = [f"{value:,}\n({p:.1f}%)" for value, p in zip(per_bc[col], per_bc[pct])]
        ax.bar_label(ax.containers[0], labels=labels, fontsize=8, padding=2)
 
        ax.set(xlabel="", ylabel=ylabel)
        ax.margins(y=0.18)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.grid(axis="x", visible=False)
        sns.despine(ax=ax)
 
    # Rotate names when there are many barcodes
    if len(order) > 8:
        axes[1].tick_params(axis="x", rotation=45)
 
    fig.suptitle(f"Reads and Bases per Barcode (n={len(data):,} reads)",
                 fontsize=16, fontweight="bold")
 
    # Save figure
    os.makedirs(outdir, exist_ok=True)
    fig_file = os.path.join(outdir, "barcode_counts.png")
 
    fig.savefig(fig_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return fig_file