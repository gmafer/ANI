#!/usr/bin/env bash

set -euo pipefail

KEYWORD="${1:?Usage: $0 KEYWORD}"
COVERAGE=50
CUT_LABELS=(150 250 500 1K)

for CUT_LABEL in "${CUT_LABELS[@]}"; do
    IN_DIR="data/clean/ANI_tables_sorted/${CUT_LABEL}mer"
    OUTPUT="${IN_DIR}/ALL_${COVERAGE}_${KEYWORD}_${CUT_LABEL}mer_ANI_AF_combined.tsv"

    mkdir -p "$IN_DIR"
    : > "$OUTPUT"

    for LIST_FILE in lists/*_lists.txt; do
        [[ -f "$LIST_FILE" ]] || continue

        TAX=$(basename "$LIST_FILE" _lists.txt)
        ANI="${IN_DIR}/ANI_${COVERAGE}_percentage_table_${TAX}_sorted.txt"
        LENGTH="${IN_DIR}/ANI_${COVERAGE}_length_table_${TAX}_sorted.txt"
        AF="${IN_DIR}/AF_${COVERAGE}_table_${TAX}_sorted.txt"

        printf '=== TAX GROUP: %s ===\n\n' "$TAX" >> "$OUTPUT"

        if [[ -f "$ANI" ]]; then
            printf '[ ANI_percentage ]\n' >> "$OUTPUT"
            cat "$ANI" >> "$OUTPUT"
            printf '\n' >> "$OUTPUT"
        fi

        if [[ -f "$LENGTH" ]]; then
            printf '[ ANI_length ]\n' >> "$OUTPUT"
            cat "$LENGTH" >> "$OUTPUT"
            printf '\n' >> "$OUTPUT"
        fi

        if [[ -f "$AF" ]]; then
            printf '[ AF_alignment_fraction ]\n' >> "$OUTPUT"
            cat "$AF" >> "$OUTPUT"
            printf '\n' >> "$OUTPUT"
        fi

        printf '%s\n\n' '--------------------------------------------------' >> "$OUTPUT"
    done

    ROOT_COPY="$(basename "$OUTPUT")"
    cp "$OUTPUT" "$ROOT_COPY"

    echo "Combined ${CUT_LABEL}mer report: ${OUTPUT}"
    echo "Project-root copy: ${ROOT_COPY}"
done
