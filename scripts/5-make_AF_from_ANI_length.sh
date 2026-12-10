#!/usr/bin/env bash

set -euo pipefail

PROJECT="${1:?Usage: $0 PROJECT_NAME}"
COVERAGE=50
CUT_LABELS=(150 250 500 1K)

for CUT_LABEL in "${CUT_LABELS[@]}"; do
    TABLE_DIR="data/clean/ANI_tables_sorted/${CUT_LABEL}mer"
    COMBINED_OUTPUT="data/clean/AF_combined_${PROJECT}_${CUT_LABEL}mer.tsv"

    mkdir -p "$TABLE_DIR"
    : > "$COMBINED_OUTPUT"

    for LIST_FILE in lists/*_lists.txt; do
        [[ -f "$LIST_FILE" ]] || continue

        TAX=$(basename "$LIST_FILE" _lists.txt)
        INPUT_FILE="${TABLE_DIR}/ANI_${COVERAGE}_length_table_${TAX}_sorted.txt"
        OUTPUT_FILE="${TABLE_DIR}/AF_${COVERAGE}_table_${TAX}_sorted.txt"

        if [[ ! -f "$INPUT_FILE" ]]; then
            echo "WARNING: ${INPUT_FILE} not found; skipping ${TAX}" >&2
            continue
        fi

        echo "Computing ${CUT_LABEL}mer AF matrix for ${TAX}"

        awk -F '\t' -v OFS="\t" '
            NR == 1 {
                for (column = 2; column <= NF; column++) {
                    header[column - 1] = $column
                }
                count = NF - 1
                next
            }
            {
                row_name = $1
                order[NR - 1] = row_name
                for (column = 2; column <= NF; column++) {
                    value[row_name, header[column - 1]] = $column
                }
            }
            END {
                for (row = 1; row <= count; row++) {
                    row_name = order[row]
                    diagonal[row_name] = value[row_name, row_name]
                }

                printf "AF"
                for (row = 1; row <= count; row++) {
                    printf OFS "%s", order[row]
                }
                printf "\n"

                for (row = 1; row <= count; row++) {
                    row_name = order[row]
                    denominator = diagonal[row_name]
                    printf "%s", row_name

                    for (column = 1; column <= count; column++) {
                        column_name = order[column]
                        aligned = value[row_name, column_name]

                        if (aligned == "" || denominator == "" || aligned == "NA" || denominator == "NA" || denominator + 0 <= 0) {
                            printf OFS "NA"
                        } else if (row_name == column_name) {
                            printf OFS "100"
                        } else {
                            printf OFS "%0.4f", (aligned + 0) / (denominator + 0) * 100
                        }
                    }
                    printf "\n"
                }
            }
        ' "$INPUT_FILE" > "$OUTPUT_FILE"

        printf '%s\n' "$TAX" >> "$COMBINED_OUTPUT"
        cat "$OUTPUT_FILE" >> "$COMBINED_OUTPUT"
        printf '\n' >> "$COMBINED_OUTPUT"

        echo "  AF matrix: ${OUTPUT_FILE}"
    done

    echo "Combined ${CUT_LABEL}mer AF table: ${COMBINED_OUTPUT}"
done
