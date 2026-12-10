#!/usr/bin/env bash

#SBATCH --account=emm2
#SBATCH --job-name=ANI_DB_150_250_500_1000
#SBATCH --mem=50G
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --output=data/logs/ANI_DB_prep_150_250_500_1000_%A_%a.out
#SBATCH --error=data/logs/ANI_DB_prep_150_250_500_1000_%A_%a.err
#SBATCH --array=1-2%2

set -euo pipefail

DATA_PATH=data/clean/blastdb
CUT_SIZES="150 250 500 1000"

mkdir -p "${DATA_PATH}" data/logs

source scripts/ani_common.sh
LIST_FILE=$(ani_array_list)
TAX=$(basename "$LIST_FILE" _lists.txt)
SAMPLE_LINES=$(ani_samples "$LIST_FILE")
mapfile -t SAMPLES <<< "$SAMPLE_LINES"

module load blast
module load python/3.8.5
module load seqkit

echo "Processing: ${TAX}"
echo "Query fragment sizes: ${CUT_SIZES} bp"

DATA_PATH="${DATA_PATH}/${TAX}"
mkdir -p "$DATA_PATH"

TEMP_PATH="data/clean/temp_${TAX}"
rm -rf "${TEMP_PATH}"
mkdir -p "${TEMP_PATH}"

for SAMPLE in "${SAMPLES[@]}"; do

    echo "  Sample: ${SAMPLE}"

    SCAFF="data/clean/scaffolds_needed/${TAX}_scaffolds/${SAMPLE}_filter3_scaffolds.fasta"
    if [[ ! -s "$SCAFF" ]]; then
        echo "ERROR: missing exact FASTA: $SCAFF" >&2
        exit 1
    fi

    FILTERED_FASTA="${TEMP_PATH}/${SAMPLE}_min1kb.fasta"
    seqkit seq -m 1000 "${SCAFF}" > "${FILTERED_FASTA}"
    [[ -s "$FILTERED_FASTA" ]] || { echo "ERROR: no scaffolds >=1000 bp: $SCAFF" >&2; exit 1; }

    for CUT_SIZE in ${CUT_SIZES}; do
        case "${CUT_SIZE}" in
            1000) CUT_LABEL=1K ;;
            *) CUT_LABEL=${CUT_SIZE} ;;
        esac

        QUERY_FASTA="${TEMP_PATH}/${SAMPLE}_min1kb.split.${CUT_LABEL}mer.fasta"

        echo "    Creating ${CUT_SIZE} bp queries: ${QUERY_FASTA}"
        pyfasta split -k "${CUT_SIZE}" -n 1 "${FILTERED_FASTA}"

        if [ ! -s "${QUERY_FASTA}" ]; then
            echo "ERROR: pyfasta did not create ${QUERY_FASTA}" >&2
            exit 1
        fi
    done

    echo "    Creating BLAST database: ${DATA_PATH}/${SAMPLE}_blastdb"
    makeblastdb \
        -in "${SCAFF}" \
        -dbtype nucl \
        -out "${DATA_PATH}/${SAMPLE}_blastdb"
done

