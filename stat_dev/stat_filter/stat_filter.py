import os

def stat_filter_reads(df, output, min_len=None, min_quality=None):
    filtered_df = df.copy()

    if min_len is not None:
        filtered_df = filtered_df[filtered_df["seq_len"] >= min_len]

    if min_quality is not None:
        filtered_df = filtered_df[filtered_df["mean_qual"] >= min_quality]

    os.makedirs(output, exist_ok=True)
    output_file = os.path.join(output, "filtered_reads.tsv")
    filtered_df.to_csv(output_file, sep="\t", index=False)

    return filtered_df


if __name__ == "__main__":
    import pandas as pd

    # test code
    read_df = pd.read_csv("data/per-read.tsv", sep="\t")
    result = stat_filter_reads(df=read_df, output="test", min_len=1000, min_quality=10)
    print(result.head()) # for testing