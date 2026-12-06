import os
import pandas as pd
from stat_dev.combine_stats.read_stats import summarize_reads

def stat_filter_reads(df, output, min_len=None, max_len=None, min_quality=None, max_quality=None, barcode=None):
    filtered_df = df.copy()

    if min_len is not None:
        filtered_df = filtered_df[filtered_df["seq_len"] >= min_len]

    if max_len is not None:
        filtered_df = filtered_df[filtered_df["seq_len"] <= max_len]

    if min_quality is not None:
        filtered_df = filtered_df[filtered_df["mean_qual"] >= min_quality]

    if max_quality is not None:
        filtered_df = filtered_df[filtered_df["mean_qual"] <= max_quality]

    if barcode is not None:
        filtered_df = filtered_df[filtered_df["barcode"] == barcode]


    os.makedirs(output, exist_ok=True)

    if filtered_df.empty:
        print("WARNING: no reads passed the filter")
        return filtered_df, pd.DataFrame()

    filtered_summary = summarize_reads(filtered_df)
    filtered_summary.to_csv(os.path.join(output, "filtered_stats.tsv"), sep="\t", index=False)

    return filtered_df, filtered_summary



if __name__ == "__main__":
    import pandas as pd

    # test code
    read_df = pd.read_csv("data/per-read.tsv", sep="\t")
    result, summary = stat_filter_reads(df=read_df, output="test", min_len=1000, min_quality=10)
    print(summary)
