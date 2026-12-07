#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=ANI_DB_150_250_500_1000
#SBATCH --mem=50G
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --output=data/logs/ANI_DB_prep_150_250_500_1000_%A_%a.out
#SBATCH --error=data/logs/ANI_DB_prep_150_250_500_1000_%A_%a.err
#SBATCH --array=1-2%2

set -eu

DATA_PATH=data/clean/blastdb
CUT_SIZES="150 250 500 1000"

mkdir -p "${DATA_PATH}" data/logs

TAX=$(ls lists/ | sed 's/_lists.txt//g' | awk "NR == ${SLURM_ARRAY_TASK_ID}")

if [ -z "${TAX}" ] || [ ! -f "lists/${TAX}_lists.txt" ]; then
    echo "ERROR: no taxon list found for array task ${SLURM_ARRAY_TASK_ID}" >&2
    exit 1
fi

module load blast
module load python/3.8.5
module load seqkit

echo "Processing: ${TAX}"
echo "Query fragment sizes: ${CUT_SIZES} bp"

TEMP_PATH="data/clean/temp_${TAX}"
rm -rf "${TEMP_PATH}"
mkdir -p "${TEMP_PATH}"

while IFS= read -r SAMPLE || [ -n "${SAMPLE}" ]; do
    [ -n "${SAMPLE}" ] || continue

    echo "  Sample: ${SAMPLE}"

    set -- data/clean/scaffolds_needed/"${TAX}_scaffolds"/"${SAMPLE}"*.fasta
    if [ "$#" -ne 1 ] || [ ! -f "$1" ]; then
        echo "ERROR: expected exactly one FASTA file for ${SAMPLE}, found $#" >&2
        exit 1
    fi
    SCAFF=$1

    FILTERED_FASTA="${TEMP_PATH}/${SAMPLE}_min1kb.fasta"
    seqkit seq -m 1000 "${SCAFF}" > "${FILTERED_FASTA}"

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
done < "lists/${TAX}_lists.txt"

