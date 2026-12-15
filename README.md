# ReadAngler

Extract FASTQ records whose headers are present in an (MGE) FASTA alignment output during a BeeGees pipeline run.

## Installation

ReadAngler requires [SeqKit](https://bioinf.shenwei.me/seqkit/) >= 2.0, GNU coreutils, and awk.

To install SeqKit into a conda environment `read_qc`:
```bash
conda create -n read_qc bioconda::seqkit
```

GNU coreutils and awk are pre-installed on most Linux systems and macOS.

### Getting started

Clone or download `ReadAngler.sh` and run it directly.
```bash
git clone https://github.com/museomics/ReadAngler.git
cd ReadAngler
bash ReadAngler.sh -h
```

## Overview

`ReadAngler.sh` filters FASTQ files to retain only reads whose IDs appear in a FASTA alignment. Two matching modes are available:

- **Strict mode** (default): only reads whose IDs are present in the FASTA are extracted. R1 and R2 outputs are not guaranteed to be in sync.
- **Pair rescue mode** (`-k`): matching is performed on the FRAGMENT key (the read header with the trailing `_1`/`_2` read-number stripped). Any fragment matched by either mate is pulled from both FASTQs, so R1 and R2 are equal in size and in sync.

Read-pair assignment uses the read-number field of the AVITI/bases2fastq header (e.g. `...:0526_1:N:0:IDX+IDX` -> R1). If no such field is found, all IDs are treated as single-end.

If the reads were merged before alignment (BeeGees merge mode), provide the merged FASTQ with `-m`. Reads found in the merged file are written to a separate `_merged.extracted.fastq.gz` output.

> [!NOTE]
> Matching is strict by default.

## Usage

### Single sample

```bash
sbatch ReadAngler.sh -f aln.fasta -1 sample_R1.fastq.gz \
    -2 sample_R2.fastq.gz [-m sample_merged.fastq.gz] [-k] -o out_dir
```

Both `-1` and `-2` are required. When `-m` is given, three outputs are produced (R1, R2 and merged); otherwise only R1 and R2.

### Batch mode (SLURM array)

```bash
sbatch --array=0-$((N-1)) ReadAngler.sh \
    -B /path/to/BeeGees_output/[batch] \
    -V /path/to/BeeGees_[batch]_validated_barcodes.fasta \
    -k \
    -o out_dir
```

`N` is the number of headers in the validated barcodes file; each array task processes one sample.

All FASTA and FASTQ paths are derived from the validated barcodes file. The header suffix determines where the alignment is found. Paths are relative to the plate root given with `-B`.

| Header suffix     | Mode   | Alignment directory                                                                          | File name                        |
|-------------------|--------|----------------------------------------------------------------------------------------------|----------------------------------|
| *(none)*          | concat | `03_barcode_recovery/concat_mode/alignment/`                                                 | `{base}` with `_align_` inserted before the sample ID, `.fas` |
| `_merge`          | merge  | `03_barcode_recovery/merge_mode/alignment/`                                                  | as above                         |
| `_fcleaner`       | concat | `03_barcode_recovery/concat_mode/fasta_cleaner/05_cleaned_consensus/filter_pass_seqs/`       | `{base}_cleaned.fasta`           |
| `_fcleaner_merge` | merge  | `03_barcode_recovery/merge_mode/fasta_cleaner/05_cleaned_consensus/filter_pass_seqs/`        | `{base}_cleaned.fasta`           |

`{base}` is the header with its suffix removed.

R1 and R2 are always taken from `01_preprocessing/concat_mode/trimmed_data/{sample}/{sample}_R1_trimmed.fastq.gz` and `..._R2_trimmed.fastq.gz`. For `_merge` and `_fcleaner_merge` samples, the merged FASTQ is also added from `01_preprocessing/merge_mode/trimmed_data/{sample}/{sample}_merged_clean.fastq`.

## Options

| Option | Description |
|--------|-------------|
| `-f FILE` | Input FASTA alignment (single-sample mode) |
| `-1 FILE` | Input R1 (forward) FASTQ(.gz) (single-sample mode, required) |
| `-2 FILE` | Input R2 (reverse) FASTQ(.gz) (single-sample mode, required) |
| `-m FILE` | Merged FASTQ(.gz), for reads merged before alignment (optional) |
| `-B DIR` | Plate root directory (batch mode; requires `-V`) |
| `-V FILE` | Validated barcodes FASTA (batch mode) |
| `-x STR` | Suffix to strip from FASTA basename to get sample name (e.g. `-x '_aligned'`) |
| `-o DIR` | Output directory (default: `./extracted_reads`) |
| `-t INT` | Threads (default: `$SLURM_CPUS_PER_TASK` or 4) |
| `-e STR` | Conda environment to activate (default: `read_qc`) |
| `-k` | Pair rescue: keep complete pairs even when only one mate is in the alignment |
| `-i` | Keep intermediate ID list files |
| `-v` | Verbose: log a per-fragment status table and the full read headers written to each output file |
| `-h` | Show help |