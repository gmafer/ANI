#!/usr/bin/env bash

set -euo pipefail
shopt -s nullglob

PROJECT="${1:?Usage: $0 PROJECT_NAME}"
PROJECT_LABEL="${PROJECT#ANI_}"
OUTPUT_DIR="outputs_ANI_${PROJECT_LABEL}"

mkdir -p "$OUTPUT_DIR"

OUTPUT_FILES=(
    ALL_50_"${PROJECT}"_*mer_ANI_AF_combined.tsv
    histogram_data_"${PROJECT}".tsv
)

COPIED_FILES=0

for OUTPUT_FILE in "${OUTPUT_FILES[@]}"; do
    [[ -f "$OUTPUT_FILE" ]] || continue
    cp "$OUTPUT_FILE" "$OUTPUT_DIR/"
    COPIED_FILES=$((COPIED_FILES + 1))
done

PLOT_DIR="blast_distributions_jpg_${PROJECT}"

if [[ -d "$PLOT_DIR" ]]; then
    cp -R "$PLOT_DIR" "$OUTPUT_DIR/"
else
    echo "WARNING: histogram directory not found: ${PLOT_DIR}" >&2
fi

if (( COPIED_FILES == 0 )); then
    echo "ERROR: no final output files found for project ${PROJECT}" >&2
    exit 1
fi

echo "Collected ${COPIED_FILES} files in: ${OUTPUT_DIR}"

if [[ -d "$OUTPUT_DIR/$PLOT_DIR" ]]; then
    echo "Histogram directory: ${OUTPUT_DIR}/${PLOT_DIR}"
fi
