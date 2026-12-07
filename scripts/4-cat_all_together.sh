#!/usr/bin/env bash

set -euo pipefail
shopt -s nullglob

PROJECT="${1:?Usage: $0 PROJECT_NAME}"
COVERAGE=50
CUT_LABELS=(150 250 500 1K)

for CUT_LABEL in "${CUT_LABELS[@]}"; do
    IN_DIR="data/clean/ANI_tables_sorted/${CUT_LABEL}mer"
    PERCENTAGE_OUTPUT="data/clean/ANI_percentage_combined_${PROJECT}_${CUT_LABEL}mer.tsv"
    LENGTH_OUTPUT="data/clean/ANI_length_combined_${PROJECT}_${CUT_LABEL}mer.tsv"

    : > "$PERCENTAGE_OUTPUT"
    PERCENTAGE_FILES=("${IN_DIR}"/ANI_${COVERAGE}_percentage_table_*_sorted.txt)

    if (( ${#PERCENTAGE_FILES[@]} == 0 )); then
        echo "WARNING: no ANI percentage tables found in ${IN_DIR}" >&2
    fi

    for FILE in "${PERCENTAGE_FILES[@]}"; do
        NAME=$(basename "$FILE")
        NAME="${NAME#ANI_${COVERAGE}_percentage_table_}"
        NAME="${NAME%_sorted.txt}"

        printf '%s\n' "$NAME" >> "$PERCENTAGE_OUTPUT"
        cat "$FILE" >> "$PERCENTAGE_OUTPUT"
        printf '\n' >> "$PERCENTAGE_OUTPUT"
    done

    : > "$LENGTH_OUTPUT"
    LENGTH_FILES=("${IN_DIR}"/ANI_${COVERAGE}_length_table_*_sorted.txt)

    if (( ${#LENGTH_FILES[@]} == 0 )); then
        echo "WARNING: no ANI length tables found in ${IN_DIR}" >&2
    fi

    for FILE in "${LENGTH_FILES[@]}"; do
        NAME=$(basename "$FILE")
        NAME="${NAME#ANI_${COVERAGE}_length_table_}"
        NAME="${NAME%_sorted.txt}"

        printf '%s\n' "$NAME" >> "$LENGTH_OUTPUT"
        cat "$FILE" >> "$LENGTH_OUTPUT"
        printf '\n' >> "$LENGTH_OUTPUT"
    done

    echo "Combined ${CUT_LABEL}mer ANI percentage table: ${PERCENTAGE_OUTPUT}"
    echo "Combined ${CUT_LABEL}mer ANI length table: ${LENGTH_OUTPUT}"
done
