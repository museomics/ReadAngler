#!/bin/bash
#SBATCH --job-name=read_angler
#SBATCH --partition=medium
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=read_angler_%A_%a.out
#SBATCH --error=read_angler_%A_%a.err

# ---------------------------------------------------------------------------
# ReadAngler.sh
#
# Extract FASTQ records whose headers are present in a FASTA alignment.
#
# Always requires paired-end reads: -1 (R1, forward reads) and -2 (R2,
# reverse reads). If reads were also merged before alignment (e.g. with
# FLASH or BBMerge), provide the merged file with -m. When -m is given,
# three output files are produced: R1 extracted, R2 extracted, and merged
# extracted. Without -m, only R1 and R2 outputs are produced.
#
# Matching is STRICT by default: only read IDs that appear in the FASTA are
# pulled, so R1 and R2 outputs are NOT guaranteed to be in sync.
#
# With -k (pair rescue), matching is done on the FRAGMENT key (the header
# with the trailing _1 / _2 read-number stripped). Any fragment matched by
# either mate is pulled from both FASTQs, so R1 and R2 are equal in size
# and in sync.
#
# Read-pair assignment is taken from the read-number field of the AVITI /
# bases2fastq header (e.g. ...:0526_1:N:0:IDX+IDX -> R1). If no such field
# is found, all IDs are treated as single-end.
#
# Requires: seqkit (>=2.0), GNU coreutils, awk
#
# Usage:
#   sbatch ReadAngler.sh -f aln.fasta \
#       -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
#       [-m sample_merged.fastq.gz] -o out_dir
#
# Usage (batch / array over many samples):
#   sbatch --array=0-$((N-1)) read_angler.sh \
#       -B /path/to/BeeGees_output/[batch] \
#       -V /path/to/BeeGees_[batch]_validated_barcodes.fasta \
#       -k -o out_dir
#   Derives all FASTA and FASTQ paths automatically from the validated barcodes
#   file. Header suffixes in the validated file determine the source directory:
#     (none)          -> concat_mode/alignment/
#     _merge          -> merge_mode/alignment/
#     _fcleaner       -> concat_mode/fasta_cleaner/.../filter_pass_seqs/
#     _fcleaner_merge -> merge_mode/fasta_cleaner/.../filter_pass_seqs/
#   R1/R2 always from: concat_mode/trimmed_data/{sample}/
#   Merged FASTQ auto-added for _merge and _fcleaner_merge samples from:
#   merge_mode/trimmed_data/{sample}/
#
# Options:
#   -f FILE   input FASTA alignment (single-sample mode)
#   -1 FILE   R1 (forward) FASTQ(.gz) [required]
#   -2 FILE   R2 (reverse) FASTQ(.gz) [required]
#   -m FILE   merged FASTQ(.gz) — reads merged before alignment (e.g. FLASH
#             output) [optional]; when provided, SE/unassigned IDs from the
#             alignment are extracted from this file rather than from R1
#   -V FILE   validated barcodes FASTA; used with -B (auto batch mode)
#   -B DIR    plate root directory (auto batch mode); requires -V. 
#   -x STR    suffix to strip from FASTA basename to get sample name
#             (e.g. -x '_aligned') [default: none]
#   -o DIR    output directory [default: ./extracted_reads]
#   -t INT    threads [default: SLURM_CPUS_PER_TASK or 4]
#   -e STR    conda environment to activate [default: read_qc]
#   -k        pair rescue: keep complete pairs even when only one mate is
#             present in the alignment [default: strict, off]
#   -i        keep intermediate ID list files
#   -v        verbose: log a per-fragment status table and the full read
#             headers written to each output file
#   -h        show this help
# ---------------------------------------------------------------------------

set -euo pipefail

FASTA=""; R1=""; R2=""; MERGED=""
VALIDATED=""; PLATE_ROOT=""; SAMPLE_SUFFIX=""
OUTDIR="./extracted_reads"
THREADS="${SLURM_CPUS_PER_TASK:-4}"
CONDA_ENV="read_qc"
KEEP_IDS=0
KEEP_PAIRS=0
VERBOSE=0

usage() { sed -n '/^# ----/,/^# ----$/p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while getopts "f:1:2:m:V:B:x:o:t:e:kivh" opt; do
    case "$opt" in
        f) FASTA="$OPTARG" ;;
        1) R1="$OPTARG" ;;
        2) R2="$OPTARG" ;;
        m) MERGED="$OPTARG" ;;
        V) VALIDATED="$OPTARG" ;;
        B) PLATE_ROOT="$OPTARG" ;;
        x) SAMPLE_SUFFIX="$OPTARG" ;;
        o) OUTDIR="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        e) CONDA_ENV="$OPTARG" ;;
        k) KEEP_PAIRS=1 ;;
        i) KEEP_IDS=1 ;;
        v) VERBOSE=1 ;;
        h) usage 0 ;;
        *) usage 1 ;;
    esac
done

log()  { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
die()  { printf '[ERROR] %s\n' "$*" >&2; exit 1; }
warn() { printf '[WARN]  %s\n' "$*" >&2; }

# --- environment -----------------------------------------------------------
if [[ -n "$CONDA_ENV" ]]; then
    # shellcheck disable=SC1091
    if [[ -n "${CONDA_EXE:-}" ]]; then
        source "$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
    elif command -v conda >/dev/null 2>&1; then
        source "$(conda info --base)/etc/profile.d/conda.sh"
    else
        die "conda not found but -e '$CONDA_ENV' was requested"
    fi
    conda activate "$CONDA_ENV" || die "could not activate conda env '$CONDA_ENV'"
fi

command -v seqkit >/dev/null 2>&1 || die "seqkit not found in PATH (use -e to activate a conda env)"

# --- mode resolution -------------------------------------------------------
MODE=""
if [[ -n "$FASTA" || -n "$R1" || -n "$R2" ]]; then
    [[ -n "$FASTA" ]] || die "single-sample mode needs -f (FASTA alignment)"
    [[ -n "$R1" ]]    || die "single-sample mode needs -1 (R1 forward reads)"
    [[ -n "$R2" ]]    || die "single-sample mode needs -2 (R2 reverse reads)"
    MODE="single"
elif [[ -n "$PLATE_ROOT" ]]; then
    [[ -n "$VALIDATED" ]] || die "auto batch mode (-B) requires -V (validated barcodes file)"
    [[ -d "$PLATE_ROOT" ]] || die "plate root directory not found: $PLATE_ROOT"
    MODE="auto_batch"
else
    usage 1
fi

mkdir -p "$OUTDIR" logs

# --- helpers ---------------------------------------------------------------

# awk function shared by the ID-splitting and pair-rescue steps. Returns the
# 'fragment key' for a read ID (the header up to and including the read-number
# field, with the trailing _1 / _2 removed).
AWK_FRAG='function frag(id,   a, n, i, key) {
    n = split(id, a, ":")
    if (n >= 4) { key = a[1]; for (i = 2; i <= n - 3; i++) key = key ":" a[i] }
    else        { key = id }
    sub(/_[12]$/, "", key)
    return key
}'

# Pull IDs from a FASTA and split them into R1 / R2 / unpaired lists.
# The read-number field is the 4th-from-last colon-delimited field of the
# bases2fastq header (...:0526_1:N:0:IDX+IDX). Duplicate IDs are collapsed.
split_ids() {
    local fasta="$1" prefix="$2"
    local all="${prefix}.all.ids"

    if [[ "$fasta" == *.gz ]]; then gzip -cd -- "$fasta"; else cat -- "$fasta"; fi \
        | awk '/^>/ { sub(/^>/, ""); sub(/[ \t].*$/, ""); if (length($0)) print }' \
        | LC_ALL=C sort -u > "$all"

    [[ -s "$all" ]] || die "no sequence headers found in $fasta"

    awk -F: -v r1="${prefix}.R1.ids" -v r2="${prefix}.R2.ids" -v un="${prefix}.SE.ids" '
        {
            n = (NF >= 4) ? $(NF-3) : $0
            if      (n ~ /_1$/) print > r1
            else if (n ~ /_2$/) print > r2
            else                print > un
        }' "$all"

    for f in "${prefix}.R1.ids" "${prefix}.R2.ids" "${prefix}.SE.ids"; do
        [[ -f "$f" ]] || : > "$f"
    done

    # No read-number field anywhere -> treat the whole set as single-end.
    if [[ ! -s "${prefix}.R1.ids" && ! -s "${prefix}.R2.ids" ]]; then
        cp "$all" "${prefix}.SE.ids"
        : > "${prefix}.R1.ids"; : > "${prefix}.R2.ids"
    fi
}

# Pair rescue. Collapse the alignment IDs to 'fragment keys', then scan the
# real headers of each FASTQ and keep every header whose fragment key was
# matched. This gives exact full-header ID lists for seqkit grep without
# having to guess what an absent mate's header looked like.
rescue_ids() {
    local prefix="$1" r1="$2" r2="$3"
    local keys="${prefix}.frag.keys"

    awk "$AWK_FRAG"' { print frag($0) }' "${prefix}.all.ids" | LC_ALL=C sort -u > "$keys"
    log "pair rescue: $(wc -l < "$keys") unique fragment key(s) in alignment"

    local f
    for f in R1 R2; do
        local fq; [[ "$f" == R1 ]] && fq="$r1" || fq="$r2"
        [[ -n "$fq" && -f "$fq" ]] || continue
        seqkit seq -n -j "$THREADS" "$fq" \
            | awk "$AWK_FRAG"'
                NR == FNR { want[$0]; next }
                {
                    id = $0; sub(/[ \t].*$/, "", id)
                    if (frag(id) in want) print $0
                }' "$keys" - > "${prefix}.${f}.ids"
    done
}

# Verbose: per-fragment status table built from the alignment IDs.
status_table() {
    local prefix="$1"
    log "  fragment status table (alignment: $(wc -l < "${prefix}.all.ids") header(s)):"
    awk -v rescue="$KEEP_PAIRS" "$AWK_FRAG"'
        {
            id = $0
            n = split(id, a, ":")
            num = (n >= 4) ? a[n-3] : id
            k = frag(id)
            if (!(k in seen)) { seen[k] = 1; order[++c] = k }
            if      (num ~ /_1$/) r1[k] = 1
            else if (num ~ /_2$/) r2[k] = 1
            else                  un[k] = 1
        }
        END {
            for (i = 1; i <= c; i++) {
                k = order[i]
                if      (k in un)                 s = "unassigned (no read-number field)"
                else if ((k in r1) && (k in r2)) {s = "R1+R2";   both++}
                else if (k in r1)                {s = rescue ? "R1-only -> R2 rescued" : "R1-only (dropped from R2)"; only1++}
                else                             {s = rescue ? "R2-only -> R1 rescued" : "R2-only (dropped from R1)"; only2++}
                printf "    %-58s %s\n", k, s
            }
            printf "    ---- %d fragment(s): %d complete, %d R1-only, %d R2-only\n", c, both, only1, only2
        }' "${prefix}.all.ids"
}

# Verbose: dump the read headers actually written to an output file.
log_headers() {
    local out="$1" label="$2"
    log "  $label: headers written to $(basename "$out"):"
    seqkit seq -n "$out" | sed 's/^/    /'
}

# seqkit grep + record-count sanity check.
extract() {
    local fastq="$1" idlist="$2" out="$3" label="$4"
    local wanted found
    wanted=$(wc -l < "$idlist")

    if [[ "$wanted" -eq 0 ]]; then
        warn "$label: no IDs to extract, skipping"
        return 0
    fi

    log "$label: extracting $wanted read(s) from $(basename "$fastq")"
    seqkit grep -n -f "$idlist" -j "$THREADS" "$fastq" -o "$out"

    found=$(seqkit stats -T "$out" | awk 'NR==2 {print $4}')
    log "$label: wrote $found record(s) -> $out"
    if [[ "$found" -ne "$wanted" ]]; then
        warn "$label: $wanted ID(s) requested but $found record(s) found — check that the FASTA headers came from this FASTQ (and were not renamed by the aligner)"
    fi

    [[ "$VERBOSE" -eq 1 ]] && log_headers "$out" "$label"
    return 0
}

process_sample() {
    local sample="$1" fasta="$2" r1="$3" r2="$4" merged_fq="${5:-}"
    local prefix="$OUTDIR/${sample}.ids"

    log "=== $sample ==="
    [[ -f "$fasta" ]] || die "$sample: FASTA not found: $fasta"
    [[ -f "$r1" ]]    || die "$sample: R1 FASTQ not found: $r1"
    [[ -f "$r2" ]]    || die "$sample: R2 FASTQ not found: $r2"

    split_ids "$fasta" "$prefix"
    log "$sample: $(wc -l < "${prefix}.R1.ids") R1 / $(wc -l < "${prefix}.R2.ids") R2 / $(wc -l < "${prefix}.SE.ids") unassigned (no read-number field) ID(s) in alignment"
    [[ "$VERBOSE" -eq 1 ]] && status_table "$prefix"

    # When a merged file is provided, merged reads inherit the _1 suffix and
    # land in R1.ids alongside genuine R1 reads. Identify them BEFORE pair
    # rescue so they are not discarded (rescue scans R1/R2 FASTQs where merged
    # reads are absent). Query all.ids against the merged file directly.
    : > "${prefix}.merged.ids"
    if [[ -n "$merged_fq" && -f "$merged_fq" ]]; then
        seqkit grep -n -f "${prefix}.all.ids" -j "$THREADS" "$merged_fq" 2>/dev/null \
            | seqkit seq -n -j "$THREADS" \
            | LC_ALL=C sort -u > "${prefix}.merged.ids"
        local n_merged
        n_merged=$(wc -l < "${prefix}.merged.ids")
        log "$sample: $n_merged ID(s) found in merged file — removing from R1.ids before rescue"
        if [[ "$n_merged" -gt 0 ]]; then
            # Remove merged IDs from R1.ids so rescue only sees genuine R1 reads
            comm -23 <(LC_ALL=C sort "${prefix}.R1.ids") "${prefix}.merged.ids" \
                > "${prefix}.R1.ids.tmp"
            mv "${prefix}.R1.ids.tmp" "${prefix}.R1.ids"
            log "$sample: $(wc -l < "${prefix}.R1.ids") genuine R1 ID(s) remaining after split"
        fi
    fi

    if [[ "$KEEP_PAIRS" -eq 1 ]]; then
        if [[ -s "${prefix}.SE.ids" ]]; then
            warn "$sample: -k has no effect on unpaired/single-end IDs"
        fi
        rescue_ids "$prefix" "$r1" "$r2"
        local n1 n2
        n1=$(wc -l < "${prefix}.R1.ids"); n2=$(wc -l < "${prefix}.R2.ids")
        log "$sample: after rescue, $n1 R1 / $n2 R2 ID(s)"
        [[ "$n1" -eq "$n2" ]] || warn "$sample: rescued R1 ($n1) and R2 ($n2) counts differ — some mates are missing from the FASTQ files themselves"
    fi

    # Merged reads
    if [[ -s "${prefix}.merged.ids" ]]; then
        extract "$merged_fq" "${prefix}.merged.ids" "$OUTDIR/${sample}_merged.extracted.fastq.gz" "$sample merged"
    fi

    # SE / unassigned IDs (no _1/_2 field at all)
    if [[ -s "${prefix}.SE.ids" ]]; then
        extract "$r1" "${prefix}.SE.ids" "$OUTDIR/${sample}_SE.extracted.fastq.gz" "$sample SE"
        warn "$sample: SE IDs (no read-number field) extracted from R1"
    fi

    # R1 (forward) reads
    if [[ -s "${prefix}.R1.ids" ]]; then
        extract "$r1" "${prefix}.R1.ids" "$OUTDIR/${sample}_R1.extracted.fastq.gz" "$sample R1"
    fi

    # R2 (reverse) reads
    if [[ -s "${prefix}.R2.ids" ]]; then
        extract "$r2" "${prefix}.R2.ids" "$OUTDIR/${sample}_R2.extracted.fastq.gz" "$sample R2"
    fi

    if [[ "$KEEP_IDS" -eq 0 ]]; then
        rm -f "${prefix}".all.ids "${prefix}".R1.ids "${prefix}".R2.ids "${prefix}".SE.ids "${prefix}".merged.ids "${prefix}".frag.keys
    fi
}

# --- run -------------------------------------------------------------------
log "seqkit: $(seqkit version 2>&1 | head -1); threads: $THREADS; mode: $MODE; pair rescue: $([[ "$KEEP_PAIRS" -eq 1 ]] && echo on || echo off)"

if [[ "$MODE" == "single" ]]; then
    sample="$(basename "$FASTA")"; sample="${sample%.gz}"
    sample="${sample%.*}"; sample="${sample%$SAMPLE_SUFFIX}"
    process_sample "$sample" "$FASTA" "$R1" "$R2" "$MERGED"
elif [[ "$MODE" == "auto_batch" ]]; then
    [[ -f "$VALIDATED" ]] || die "validated barcodes file not found: $VALIDATED"

    declare -a AUTO_FASTAS AUTO_R1S AUTO_R2S AUTO_MERGED AUTO_SAMPLES

    while IFS= read -r header; do
        [[ -z "$header" ]] && continue

        # Determine suffix type and strip to get base name
        if   [[ "$header" == *_fcleaner_merge ]]; then
            stype="fcleaner_merge"; base="${header%_fcleaner_merge}"
        elif [[ "$header" == *_fcleaner ]]; then
            stype="fcleaner";       base="${header%_fcleaner}"
        elif [[ "$header" == *_merge ]]; then
            stype="merge";          base="${header%_merge}"
        else
            stype="none";           base="$header"
        fi

        # Sample ID is the prefix before _r_ (e.g. UK001-A02)
        sampleid="${base%%_r_*}"

        # Determine FASTA directory and filename
        case "$stype" in
            none)
                fasta_dir="$PLATE_ROOT/03_barcode_recovery/concat_mode/alignment"
                fasta_name="$(echo "$base" | sed 's/_\([A-Z][A-Z0-9]*-[A-Z][0-9]*\)$/_align_\1/').fas"
                ;;
            merge)
                fasta_dir="$PLATE_ROOT/03_barcode_recovery/merge_mode/alignment"
                fasta_name="$(echo "$base" | sed 's/_\([A-Z][A-Z0-9]*-[A-Z][0-9]*\)$/_align_\1/').fas"
                ;;
            fcleaner)
                fasta_dir="$PLATE_ROOT/03_barcode_recovery/concat_mode/fasta_cleaner/05_cleaned_consensus/filter_pass_seqs"
                fasta_name="${base}_cleaned.fasta"
                ;;
            fcleaner_merge)
                fasta_dir="$PLATE_ROOT/03_barcode_recovery/merge_mode/fasta_cleaner/05_cleaned_consensus/filter_pass_seqs"
                fasta_name="${base}_cleaned.fasta"
                ;;
        esac

        fa="$fasta_dir/$fasta_name"
        r1="$PLATE_ROOT/01_preprocessing/concat_mode/trimmed_data/${sampleid}/${sampleid}_R1_trimmed.fastq.gz"
        r2="$PLATE_ROOT/01_preprocessing/concat_mode/trimmed_data/${sampleid}/${sampleid}_R2_trimmed.fastq.gz"

        # Merged FASTQ only for merge-mode samples
        merged_fq=""
        if [[ "$stype" == "merge" || "$stype" == "fcleaner_merge" ]]; then
            merged_fq="$PLATE_ROOT/01_preprocessing/merge_mode/trimmed_data/${sampleid}/${sampleid}_merged_clean.fastq"
        fi

        AUTO_FASTAS+=("$fa")
        AUTO_R1S+=("$r1")
        AUTO_R2S+=("$r2")
        AUTO_MERGED+=("$merged_fq")
        AUTO_SAMPLES+=("$sampleid")

    done < <(grep "^>" "$VALIDATED" | sed 's/^>//' | awk '{print $1}')

    log "auto batch: ${#AUTO_FASTAS[@]} sample(s) derived from $VALIDATED"

    if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
        idx="$SLURM_ARRAY_TASK_ID"
        [[ "$idx" -lt "${#AUTO_FASTAS[@]}" ]] || die "array index $idx exceeds sample count ${#AUTO_FASTAS[@]}"
        process_sample "${AUTO_SAMPLES[$idx]}" "${AUTO_FASTAS[$idx]}" "${AUTO_R1S[$idx]}" "${AUTO_R2S[$idx]}" "${AUTO_MERGED[$idx]}"
    else
        warn "not a SLURM array job — processing all ${#AUTO_FASTAS[@]} sample(s) serially"
        for i in "${!AUTO_FASTAS[@]}"; do
            process_sample "${AUTO_SAMPLES[$i]}" "${AUTO_FASTAS[$i]}" "${AUTO_R1S[$i]}" "${AUTO_R2S[$i]}" "${AUTO_MERGED[$i]}"
        done
    fi
fi

log "done. outputs in $OUTDIR"