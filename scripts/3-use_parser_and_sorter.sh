#!/usr/bin/env bash

set -euo pipefail

COVERAGE=50
CUT_LABELS=(150 250 500 1K)
TEMP_ROOT="data/clean/ANI_tables_temp"
SORTED_ROOT="data/clean/ANI_tables_sorted"

rm -rf "$TEMP_ROOT" "$SORTED_ROOT"
mkdir -p "$TEMP_ROOT" "$SORTED_ROOT"

for CUT_LABEL in "${CUT_LABELS[@]}"; do
    TEMP_DIR="${TEMP_ROOT}/${CUT_LABEL}mer"
    SORTED_DIR="${SORTED_ROOT}/${CUT_LABEL}mer"

    mkdir -p "$TEMP_DIR" "$SORTED_DIR"
    echo "Processing ANI tables for ${CUT_LABEL}mer"

    for LIST_FILE in lists/*_lists.txt; do
        [[ -f "$LIST_FILE" ]] || continue

        TAX=$(basename "$LIST_FILE" _lists.txt)
        RESULTS_DIR="data/clean/ANI_results_${COVERAGE}/${CUT_LABEL}mer/${TAX}_ANI_results"

        bash scripts/ANI_results_parser.sh \
            "$LIST_FILE" \
            "$RESULTS_DIR" \
            "$TEMP_DIR"
    done

    bash scripts/good_sorting_ANI_tables.sh \
        "$COVERAGE" \
        "$TEMP_DIR" \
        "$SORTED_DIR"
done
