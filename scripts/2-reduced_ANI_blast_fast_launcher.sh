#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=ANI_150_250_500_1K
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/ANIblast_150_250_500_1K_%A_%a.out
#SBATCH --error=data/logs/ANIblast_150_250_500_1K_%A_%a.err
#SBATCH --array=1-2%2

set -eu

module load blast
module load python/3.8.5

COVERAGE=50
CUT_SPECS="150:75 250:125 500:250 1K:500"

mkdir -p data/logs

TAX=$(ls lists/ | sed 's/_lists.txt//g' | awk "NR == ${SLURM_ARRAY_TASK_ID}")

if [ -z "${TAX}" ] || [ ! -f "lists/${TAX}_lists.txt" ]; then
    echo "ERROR: no taxon list found for array task ${SLURM_ARRAY_TASK_ID}" >&2
    exit 1
fi

echo "Processing taxon: ${TAX}"
echo "Query coverage threshold: ${COVERAGE}%"

for CUT_SPEC in ${CUT_SPECS}; do
    CUT_LABEL=${CUT_SPEC%%:*}
    MIN_ALIGNMENT=${CUT_SPEC#*:}

    OUT="data/clean/reduced_blast_1to1s/${CUT_LABEL}mer/${TAX}"
    AR="data/clean/ANI_results_${COVERAGE}/${CUT_LABEL}mer/${TAX}_ANI_results"

    rm -rf "${OUT}" "${AR}"
    mkdir -p "${OUT}" "${AR}"

    echo "  Cut: ${CUT_LABEL}mer; minimum alignment: ${MIN_ALIGNMENT} bp"

    while IFS= read -r SAMPLE || [ -n "${SAMPLE}" ]; do
        [ -n "${SAMPLE}" ] || continue

        RESULT_FILE="${AR}/ANI_results_${SAMPLE}"
        : > "${RESULT_FILE}"

        while IFS= read -r QUERY_SAMPLE || [ -n "${QUERY_SAMPLE}" ]; do
            [ -n "${QUERY_SAMPLE}" ] || continue

            QUERY_FASTA="data/clean/temp_${TAX}/${QUERY_SAMPLE}_min1kb.split.${CUT_LABEL}mer.fasta"
            BLAST_OUTPUT="${OUT}/blast_f_sc_${QUERY_SAMPLE}_to_${SAMPLE}"

            if [ ! -s "${QUERY_FASTA}" ]; then
                echo "ERROR: query FASTA not found or empty: ${QUERY_FASTA}" >&2
                exit 1
            fi

            blastn \
                -query "${QUERY_FASTA}" \
                -db "data/clean/blastdb/${SAMPLE}_blastdb" \
                -outfmt "6 qseqid length pident sseqid" \
                -max_hsps 1 \
                -qcov_hsp_perc "${COVERAGE}" \
                -max_target_seqs 1 \
                -evalue 0.00001 \
                -num_threads "${SLURM_CPUS_PER_TASK:-8}" | \
                awk -v min_alignment="${MIN_ALIGNMENT}" '$2 >= min_alignment' > "${BLAST_OUTPUT}"

            ALIGNED_LENGTH=$(awk '{sum += $2} END {print sum + 0}' "${BLAST_OUTPUT}")
            ANI=$(awk '
                { aligned += $2; identical += $2 * $3 / 100 }
                END {
                    if (aligned > 0) {
                        printf "%.10g", identical / aligned * 100
                    } else {
                        printf "NA"
                    }
                }
            ' "${BLAST_OUTPUT}")

            printf '%s\t%s\t%s\n' \
                "${BLAST_OUTPUT}" \
                "${ALIGNED_LENGTH}" \
                "${ANI}" >> "${RESULT_FILE}"
        done < "lists/${TAX}_lists.txt"
    done < "lists/${TAX}_lists.txt"
done
