# ontqc_project

A command-line tool for quality control of Oxford Nanopore (ONT) sequencing reads. It reads FASTQ files, calculates read statistics overall and per barcode, filters reads, and draws QC plots.

## Requirements

- Python 3 (tested with Python 3.15)
- [Biopython](https://biopython.org/)
- pandas
- numpy
- matplotlib
- seaborn

## Installation

Download the workflow with `git clone` and move into the project folder:

```bash
git clone https://github.com/trytomeow/ontqc_project.git
cd ontqc_project
```

Create a conda environment with the required packages and activate it:

```bash
conda create -n ontqc -c conda-forge python biopython pandas numpy matplotlib seaborn
conda activate ontqc
```

Check that the tool runs:

```bash
./ontqc -h
```

To get later updates, run `git pull` inside the `ontqc_project` folder.

## Input

- FASTQ files with the extension `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz`. Gzipped files are read directly.
- The barcode is read from the `barcode=barcodeXX` tag in each read header (for example `barcode=barcode01`). Reads without this tag are grouped as `unclassifed`.

## Usage

Run the tool from the project folder with either `./ontqc` or `python main.py`:

```bash
./ontqc <command> [options]
./ontqc -h                # list commands
./ontqc <command> -h      # options for one command
```

| Command | What it does |
|---|---|
| `statFastq` | Calculates read statistics for all reads and for each barcode, and can draw plots. |
| `filterFastq` | Writes reads that pass the filters to a new FASTQ file. |
| `previewFilterStats` | Shows the statistics of the reads that would pass the filters and draws before/after plots, without writing a FASTQ file. |

### `statFastq`

```bash
./ontqc statFastq -i data/test_ont_reads_1k.fastq.gz -o output -p -v
```

| Option | Description |
|---|---|
| `-i`, `--input` | Input FASTQ file (required) |
| `-o`, `--output` | Output directory (required) |
| `-p`, `--per-read` | Also save the per-read table |
| `-v`, `--visualization` | Draw the QC plots |

### `filterFastq`

```bash
./ontqc filterFastq -i data/test_ont_reads_1k.fastq.gz -o output/filtered.fastq.gz -m 1000 -q 10
```

| Option | Description |
|---|---|
| `-i`, `--input` | Input FASTQ file (required) |
| `-o`, `--output` | Output FASTQ file (required). Use a `.gz` ending to write a gzipped file. |
| `-m`, `--min-len` | Keep reads with length >= this value |
| `-M`, `--max-len` | Keep reads with length <= this value |
| `-q`, `--min-qual` | Keep reads with mean quality >= this value |
| `-Q`, `--max-qual` | Keep reads with mean quality < this value |
| `-b`, `--barcode` | Keep only reads from this barcode, e.g. `barcode01` |
| `-f`, `--force` | Overwrite the output file if it already exists |

Filters you leave out are not applied. The command stops with an error if the output path is the same as the input, if `--min-len` is larger than `--max-len`, or if `--min-qual` is not smaller than `--max-qual`.

### `previewFilterStats`

Use this command to try filter values before running `filterFastq`.

```bash
./ontqc previewFilterStats -i data/test_ont_reads_1k.fastq.gz -o output/preview -m 1000 -q 10
```

| Option | Description |
|---|---|
| `-i`, `--input` | Input FASTQ file (required) |
| `-o`, `--output` | Output directory (required) |
| `-m`, `--min-len` | Keep reads with length >= this value |
| `-M`, `--max-len` | Keep reads with length <= this value |
| `-q`, `--min-qual` | Keep reads with mean quality >= this value |
| `-Q`, `--max-qual` | Keep reads with mean quality <= this value |
| `-b`, `--barcode` | Keep only reads from this barcode |
| `-p`, `--per-read` | Also save the per-read table of the unfiltered reads |

The summary table of the filtered reads is printed to the screen, for example:

```
  barcode  num_seqs  sum_len  min_len  avg_len  max_len  GC(%)  AvgQual  N50  L50
      all       671  3734129     1044  5565.02    28031  41.07    13.39 8489  141
barcode01       155   841298     1044  5427.73    23613  40.86    13.64 9231   34
barcode02       516  2892831     1061  5606.26    28031  41.13    13.32 8287  108
```

If no reads pass the filters, it prints `WARNING: no reads passed the filter` and does not write `filtered_stats.tsv`.

The command also always draws two plots in the output directory:
- `before_after_filter.png` compares read length and mean quality before and after filtering, and shows the percentage of reads and bases kept for all reads and for each barcode.
- `length_vs_quality.png` shows read length against mean quality for all input reads. If you give `--min-len` or `--min-qual`, the cut-offs are drawn as dashed lines and the title shows how many reads pass them.

## Output files

| File | Written by | Content |
|---|---|---|
| `all_stats.tsv` | `statFastq`, `previewFilterStats` | Summary of all input reads, one row for `all` and one row per barcode |
| `per_read_stats.tsv` | `statFastq -p`, `previewFilterStats -p` | One row per read |
| `filtered_stats.tsv` | `previewFilterStats` | Summary of the reads that passed the filters, same columns as `all_stats.tsv` |
| `read_length_distribution.png` | `statFastq -v` | Read length distribution |
| `read_quality_distribution.png` | `statFastq -v` | Mean read quality distribution, all reads and per barcode |
| `barcode_counts.png` | `statFastq -v` | Number of reads per barcode |
| `barcode_violin.png` | `statFastq -v` | Violin plot per barcode |
| `before_after_filter.png` | `previewFilterStats` | Read length and quality before and after filtering, and % of reads and bases kept per barcode |
| `length_vs_quality.png` | `previewFilterStats` | Read length against mean quality, with the `--min-len` and `--min-qual` cut-off lines |
| filtered FASTQ | `filterFastq` | Reads that passed the filters |

### Summary columns (`all_stats.tsv`, `filtered_stats.tsv`)

| Column | Meaning |
|---|---|
| `barcode` | `all` for every read, otherwise the barcode name |
| `num_seqs` | Number of reads |
| `sum_len` | Total bases |
| `min_len`, `avg_len`, `max_len` | Shortest, mean and longest read length |
| `GC(%)` | GC content of all bases (each read weighted by its length) |
| `AvgQual` | Mean quality of all bases, calculated from error probabilities |
| `N50` | Read length at which reads of this length or longer contain half of all bases |
| `L50` | Number of reads needed to reach half of all bases |

### Per-read columns (`per_read_stats.tsv`)

| Column | Meaning |
|---|---|
| `read_id` | Read ID from the FASTQ header |
| `read_index` | Position of the read in the file, starting at 0 |
| `barcode` | Barcode of the read |
| `seq_len` | Read length |
| `mean_qual` | Mean quality of the read |
| `gc_percent` | GC content of the read (%) |
| `error` | Sum of the base error probabilities |

## How quality is calculated

Phred scores cannot be averaged directly. For example, the mean of Q10 and Q20 is not Q15. Each base score Q is converted to an error probability P = 10^(-Q/10), the probabilities are averaged, and the result is converted back with Q = -10 × log10(mean P). `mean_qual` uses the bases of one read, and `AvgQual` uses all bases in the group.

## Project structure

```
ontqc_project/
├── ontqc                  # command-line launcher (calls main.py)
├── main.py                # argument parsing and commands
├── read_fastq/            # FASTQ checks and reading
├── preprocessing/         # barcode extraction from read headers
├── filter_fastq/          # filtering and writing FASTQ (filterFastq)
├── stat_dev/
│   ├── combine_stats/     # per-read table and summary statistics
│   ├── stat_filter/       # filtering of the per-read table (previewFilterStats)
│   ├── avg_qual/          # mean quality
│   ├── gc_content/        # GC content
│   └── seq_len/           # read length
├── viz_fastq/             # plots
└── data/                  # example FASTQ files
```
