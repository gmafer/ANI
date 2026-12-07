#!/usr/bin/env bash


set -euo pipefail

echo "REMEMBER: conda activate R-4.5.1"

PROJECT="${PWD##*/}"
PROJECT="${PROJECT#ANI_}"

while true; do
    read -rp "Detected project: '${PROJECT}'. Is this correct? [Y/n]: " ANSWER
    case "$ANSWER" in
        [Yy]|[Yy][Ee][Ss]|"")
            break
            ;;
        [Nn]|[Nn][Oo])
            read -rp "Enter the correct project name: " PROJECT
            break
            ;;
        *)
            echo "Please answer yes or no."
            ;;
    esac
done

if [[ -z "$PROJECT" ]]; then
    echo "ERROR: project name cannot be empty" >&2
    exit 1
fi

echo "Running stages 3-8 for all fragment sizes: $PROJECT"

bash scripts/3-use_parser_and_sorter.sh
bash scripts/4-cat_all_together.sh "$PROJECT"
bash scripts/5-make_AF_from_ANI_length.sh "$PROJECT"
bash scripts/6-full_report.sh "$PROJECT"
Rscript scripts/7-new_histograms_ANI_review.R "$PROJECT"
bash scripts/8-collect_outputs.sh "$PROJECT"
