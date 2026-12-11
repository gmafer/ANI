#!/usr/bin/env bash
# Shared list validation and deterministic array selection. Source from project root.
ani_samples() {
    awk '
        { sub(/\r$/, ""); gsub(/^[[:space:]]+|[[:space:]]+$/, "") }
        !length($0) || /^#/ { next }
        $0 !~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/ || index($0, "_to_") {
            print "ERROR: invalid or reserved sample ID: " $0 > "/dev/stderr"; bad=1; next
        }
        seen[$0]++ {
            print "ERROR: duplicate sample ID: " $0 > "/dev/stderr"; bad=1; next
        }
        { print; n++ }
        END { if (n < 2) { print "ERROR: need >=2 samples" > "/dev/stderr"; bad=1 }; exit bad }
    ' "$1"
}
ani_array_list() {
    local LC_ALL=C
    local -a lists
    shopt -s nullglob
    lists=(lists/*_lists.txt)
    if [[ ! ${lists[0]+x} ]]; then
        echo "ERROR: no comparison lists found in lists/" >&2
        return 1
    fi
    local task_id="${SLURM_ARRAY_TASK_ID:-}"
    if [[ ! "$task_id" =~ ^[1-9][0-9]*$ ]] || (( task_id > ${#lists[@]} )); then
        echo "ERROR: invalid SLURM array task: $task_id" >&2
        return 1
    fi
    printf '%s\n' "${lists[task_id-1]}"
}


# External FASTA files may be plain or gzip-compressed.
ani_fasta_stream() {
    case "${1,,}" in
        *.gz) gzip -cd -- "$1" ;;
        *) cat -- "$1" ;;
    esac
}

# Check complete FASTA records and IUPAC nucleotide symbols (not protein FASTA).
# With pipefail, decompression or read errors also fail validation.
ani_validate_fasta() (
    set -o pipefail
    [[ -f "$1" && -r "$1" && -s "$1" ]] || return 1
    ani_fasta_stream "$1" | LC_ALL=C awk '
        { sub(/\r$/, "") }
        /^[[:space:]]*$/ { next }
        /^>/ {
            if (records && bases == 0) bad=1
            if (substr($0,2) !~ /[^[:space:]]/) bad=1
            records++; bases=0; next
        }
        {
            gsub(/[[:space:]]/, "")
            if (!records || toupper($0) !~ /^[ACGTURYSWKMBDHVN]+$/) bad=1
            bases+=length($0)
        }
        END { exit (bad || !records || !bases) }
    '
)

# Validate an external source manifest against the authoritative sample list.
# A manifest must cover every sample exactly once; never fall back to curated SAGs.
ani_validate_manifest() {
    LC_ALL=C awk -F '\t' '
        FNR == NR { expected[$0]=1; n++; next }
        {
            if (NF != 2 || !($1 in expected) || seen[$1]++ ||
                $2 !~ /^\// || $2 ~ /[\r]/) {
                print "ERROR: invalid source manifest entry: " $0 > "/dev/stderr"
                bad=1; next
            }
            valid++
        }
        END {
            if (valid != n) {
                print "ERROR: source manifest does not cover every sample exactly once" > "/dev/stderr"
                bad=1
            }
            exit bad
        }
    ' "$1" "$2"
}
