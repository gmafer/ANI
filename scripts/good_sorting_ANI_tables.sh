#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C
source scripts/ani_common.sh

COVERAGE="${1:?Usage: $0 COVERAGE INPUT_DIR OUTPUT_DIR}"
IN_DIR="${2:?Usage: $0 COVERAGE INPUT_DIR OUTPUT_DIR}"
OUT_DIR="${3:?Usage: $0 COVERAGE INPUT_DIR OUTPUT_DIR}"

mkdir -p "$OUT_DIR"

sort_table() {
    local table_type="$1"
    local header_label="$2"

    for LIST_FILE in lists/*_lists.txt; do
        [[ -f "$LIST_FILE" ]] || continue

        local tax
        local input_file
        local output_file

        tax=$(basename "$LIST_FILE" _lists.txt)
        input_file="${IN_DIR}/ANI_${table_type}_table_${tax}.txt"
        output_file="${OUT_DIR}/ANI_${COVERAGE}_${table_type}_table_${tax}_sorted.txt"

        if [[ ! -f "$input_file" ]]; then
            echo "ERROR: input table not found: ${input_file}" >&2
            return 1
        fi

        local ordered
        ordered=$(ani_samples "$LIST_FILE" | sort)
        awk -F '\t' -v ordered="$ordered" -v header_label="$header_label" '
            NR == 1 {
                for (column = 2; column <= NF; column++) {
                    header[column - 1] = $column
                }
                next
            }
            {
                order[NR - 1] = $1
                for (column = 2; column <= NF; column++) {
                    matrix[$1, header[column - 1]] = $column
                }
            }
            END {
                count = split(ordered, order, "\n")

                printf "%s", header_label
                for (row = 1; row <= count; row++) {
                    printf "\t%s", order[row]
                }
                printf "\n"

                for (row = 1; row <= count; row++) {
                    printf "%s", order[row]
                    for (column = 1; column <= count; column++) {
                        printf "\t%s", (matrix[order[row], order[column]] == "" ? "NA" : matrix[order[row], order[column]])
                    }
                    printf "\n"
                }
            }
        ' "$input_file" > "$output_file"

        echo "Sorted table saved to: ${output_file}"
    done
}

sort_table percentage ANI_percentage
sort_table length ANI_length
