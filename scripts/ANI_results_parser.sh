#!/usr/bin/env bash

set -euo pipefail

if [[ "$#" -ne 3 ]]; then
    echo "Usage: $0 LIST_FILE ANI_RESULTS_DIR OUTPUT_DIR" >&2
    exit 1
fi

LIST_FILE="$1"
DATA_PATH="$2"
OUT_DIR="$3"

if [[ ! -f "$LIST_FILE" ]]; then
    echo "ERROR: list file not found: ${LIST_FILE}" >&2
    exit 1
fi

if [[ ! -d "$DATA_PATH" ]]; then
    echo "ERROR: ANI results directory not found: ${DATA_PATH}" >&2
    exit 1
fi

TAX=$(basename "$LIST_FILE" _lists.txt)
N_SAMPLES=$(grep -cv '^[[:space:]]*$' "$LIST_FILE")

mkdir -p "$OUT_DIR"

TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT

{
    echo "ANI_percentage"
    grep -v '^[[:space:]]*$' "$LIST_FILE"
} > "${TMP_DIR}/ANI_PER_00HEADER"

{
    echo "ANI_length"
    grep -v '^[[:space:]]*$' "$LIST_FILE"
} > "${TMP_DIR}/ANI_LENGTH_00HEADER"

COUNT=0

while IFS= read -r SAMPLE || [[ -n "$SAMPLE" ]]; do
    [[ -n "$SAMPLE" ]] || continue

    COUNT=$((COUNT + 1))
    INPUT_FILE="${DATA_PATH}/ANI_results_${SAMPLE}"
    PERCENTAGE_FILE="${TMP_DIR}/ANI_PER_${SAMPLE}"
    LENGTH_FILE="${TMP_DIR}/ANI_LENGTH_${SAMPLE}"

    echo "  [${COUNT}/${N_SAMPLES}] Parsing ${SAMPLE}"

    if [[ ! -f "$INPUT_FILE" ]]; then
        echo "WARNING: missing ANI result file: ${INPUT_FILE}" >&2
        {
            echo "$SAMPLE"
            awk -v count="$N_SAMPLES" 'BEGIN { for (i = 0; i < count; i++) print "NA" }'
        } > "$PERCENTAGE_FILE"
        cp "$PERCENTAGE_FILE" "$LENGTH_FILE"
        continue
    fi

    {
        echo "$SAMPLE"
        awk '{ print (NF >= 3 && $3 != "" ? $3 : "NA") }' "$INPUT_FILE"
    } > "$PERCENTAGE_FILE"

    {
        echo "$SAMPLE"
        awk '{ print (NF >= 2 && $2 != "" ? $2 : "NA") }' "$INPUT_FILE"
    } > "$LENGTH_FILE"
done < "$LIST_FILE"

paste "${TMP_DIR}"/ANI_PER_* > "${OUT_DIR}/ANI_percentage_table_${TAX}.txt"
paste "${TMP_DIR}"/ANI_LENGTH_* > "${OUT_DIR}/ANI_length_table_${TAX}.txt"

echo "ANI tables written for ${TAX} in ${OUT_DIR}"
