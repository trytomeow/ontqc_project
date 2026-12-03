import pandas as pd
import numpy as np
from read_fastq.utils import read_fastq
from stat_dev.seq_len.seq_len import calculate_seq_len
from stat_dev.avg_qual.avg_qual import mean_quality, calculate_quality_stats
from stat_dev.gc_content.gc_content import calculate_gc_per_read
from preprocessing.barcode import extract_barcode
import os

def records_to_rows(records, source_file=None):
    """Yield one QC dictionary per FASTQ record."""
    for read_index, record in enumerate(records):
        yield {
            "read_id": record.id,
            "read_index": read_index,
            "barcode": extract_barcode(record.id, record.description),
            "seq_len": calculate_seq_len(record.seq),
            "mean_qual": mean_quality(record),
            "gc_percent": calculate_gc_per_read(record.seq),
            "qual": calculate_quality_stats(record)[0],
            "error": calculate_quality_stats(record)[1],
        }

def fastq_to_dataframe(fastq_file):
    rows = records_to_rows(
        read_fastq(fastq_file),
        source_file=str(fastq_file),
    )
    return pd.DataFrame.from_records(rows)

def calculate_n50_l50(read_lengths):
    lengths = read_lengths.sort_values(ascending=False)

    if lengths.empty or lengths.sum() == 0:
        return 0, 0

    cumulative_length = lengths.cumsum()
    half_total = lengths.sum() / 2

    l50 = (cumulative_length < half_total).sum() + 1
    n50 = lengths.iloc[l50 - 1]

    return int(n50), int(l50)

def calculate_stats(data):
    total_len = data["seq_len"].sum()

    n50, l50 = calculate_n50_l50(data["seq_len"])

    stats = {
        "num_seqs": len(data),
        "sum_len": total_len,
        "min_len": data["seq_len"].min(),
        "avg_len": data["seq_len"].mean(),
        "max_len": data["seq_len"].max(),
        "GC(%)": (
            data["weighted_gc"].sum() / total_len
            if total_len > 0 else np.nan
        ),
        "AvgQual": (
            -10 * np.log10(data["error"].sum() / total_len)
            if total_len > 0 and data["error"].sum() > 0
            else np.nan
        ),
        "N50": n50,
        "L50": l50
    }

    return pd.Series(stats)

def summarize_dataframe(fastq_file, outdir, per_read=None):
    # read_df = read_df.copy()
    read_df = fastq_to_dataframe(fastq_file)
    # ------------- Calculate weighted GC ---------------
    read_df["weighted_gc"] = read_df["gc_percent"] * read_df["seq_len"]
    
    # ------------- Calculate stats for all barcodes ---------------
    all_stats = calculate_stats(read_df).to_frame().T
    all_stats.insert(0, "barcode", "all")

    # ------------- Calculate stats for each barcode ---------------
    barcode_stats = (
        read_df.groupby("barcode")
        .apply(calculate_stats, include_groups=False)
        .reset_index()
    )

    # ------------- Combine results ---------------
    final_stats = pd.concat(
        [all_stats, barcode_stats],
        ignore_index=True
    )

    # ------------- Convert integer columns -------------
    int_cols = [
        "num_seqs",
        "sum_len",
        "min_len",
        "max_len",
        "N50",
        "L50"
    ]
    final_stats[int_cols] = final_stats[int_cols].astype(int)

    # ------------- Round float columns -------------
    float_cols = [
        "avg_len",
        "AvgQual",
        "GC(%)"
    ]
    final_stats[float_cols] = final_stats[float_cols].round(2)

    # ------------- Save output --------------
    os.makedirs(outdir, exist_ok=True)
    final_stats_file = os.path.join(outdir, 'all_stats.tsv')
    final_stats.to_csv(final_stats_file, sep='\t', index=None)

    if per_read:
        per_read_file = os.path.join(outdir, 'per_read_stats.tsv')
        read_df.to_csv(per_read_file, sep='\t', index=None)
    
    return read_df, final_stats