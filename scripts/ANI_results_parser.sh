#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
[[ $# == 3 ]] || { echo "Usage: $0 LIST_FILE ANI_RESULTS_DIR OUTPUT_DIR" >&2; exit 1; }
LIST_FILE="$1"
DATA_PATH="$2"
OUT_DIR="$3"
source scripts/ani_common.sh
SAMPLE_LINES=$(ani_samples "$LIST_FILE")
TAX=$(basename "$LIST_FILE" _lists.txt)
mkdir -p "$OUT_DIR"
TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT
printf '%s\n' "$SAMPLE_LINES" | sort > "$TMP_DIR/samples"
# Key results by exact filenames, not row position. Missing comparisons become NA.
awk -F '\t' -v OFS='\t' -v data="$DATA_PATH" \
    -v per="$TMP_DIR/percentage" -v len="$TMP_DIR/length" '
    { ids[++n]=$0 }
    END {
        for (t=1; t<=n; t++) {
            target=ids[t]
            for (q=1; q<=n; q++) {
                key="blast_f_sc_" ids[q] "_to_" target
                expected[key]=q
            }
            path=data "/ANI_results_" target
            while ((rc=(getline line < path)) > 0) {
                m=split(line, a, "\t")
                key=a[1]; sub(/^.*\//, "", key)
                if (!(key in expected)) {
                    print "WARNING: unexpected comparison in " path ": " key > "/dev/stderr"
                    continue
                }
                q=expected[key]
                if (seen[q,t]++) {
                    print "ERROR: duplicate comparison in " path ": " key > "/dev/stderr"
                    exit 1
                }
                lengths[q,t]=(m>=2 && a[2] ~ /^[0-9]+$/ ? a[2] : "NA")
                anis[q,t]=(m>=3 && a[3] ~ /^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/ && a[3]+0<=100 ? a[3] : "NA")
            }
            if (rc < 0) print "WARNING: cannot read " path > "/dev/stderr"
            close(path)
            for (key in expected) delete expected[key]
        }
        printf "ANI_percentage" > per
        printf "ANI_length" > len
        for (t=1; t<=n; t++) { printf OFS "%s", ids[t] > per; printf OFS "%s", ids[t] > len }
        printf "\n" > per; printf "\n" > len
        for (q=1; q<=n; q++) {
            printf "%s", ids[q] > per; printf "%s", ids[q] > len
            for (t=1; t<=n; t++) {
                printf OFS "%s", ((q,t) in anis ? anis[q,t] : "NA") > per
                printf OFS "%s", ((q,t) in lengths ? lengths[q,t] : "NA") > len
            }
            printf "\n" > per; printf "\n" > len
        }
    }
' "$TMP_DIR/samples"
mv "$TMP_DIR/percentage" "$OUT_DIR/ANI_percentage_table_${TAX}.txt"
mv "$TMP_DIR/length" "$OUT_DIR/ANI_length_table_${TAX}.txt"
echo "ANI tables written for $TAX in $OUT_DIR (rows=query, columns=target)"
