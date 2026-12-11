
#!/usr/bin/env bash

set -uo pipefail
shopt -s nullglob

# ============================================================
# DIRECTORIES
# ============================================================

cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1

CURATED="/mnt/cold02/bio/massanalab2/02-PROCESSED_DATA/SAGs_curated"
FINAL_BASE="${CURATED}/SAGs_FINAL_GENOMES"
source scripts/ani_common.sh || exit 1

LIST_DIR="lists"

mkdir -p "$LIST_DIR" data/clean data/logs || exit 1

# ============================================================
# FUNCTION: UPDATE SLURM ARRAYS
# ============================================================

update_arrays() {

    local FILES=("$LIST_DIR"/*_lists.txt)
    local N=${#FILES[@]}
    local SCRIPT

    echo
    echo "SLURM ARRAY CONFIGURATION:"
    echo "------------------------------------------------------------"
    echo "Total comparisons: $N"

    if (( N == 0 )); then
        echo "No lists found. Arrays unchanged."
        return 0
    fi

    for SCRIPT in scripts/1-ANI_DB_prep*.sh \
                  scripts/2-reduced_ANI_blast_fast_launcher.sh; do

        [[ -f "$SCRIPT" ]] || continue

        if grep -Eq '^[[:space:]]*#SBATCH[[:space:]]+--array=' "$SCRIPT"; then

            sed -Ei \
                "s/^([[:space:]]*#SBATCH[[:space:]]+--array=)[^%[:space:]]+/\1""1-${N}/" \
                "$SCRIPT" || return 1

            echo
            echo "  $(basename "$SCRIPT")"
            grep -E '^[[:space:]]*#SBATCH[[:space:]]+--array=' "$SCRIPT"

        else

            echo "  [NO ARRAY LINE] $(basename "$SCRIPT")"

        fi

    done
}

# Allow array updates without opening the interactive menu

if [[ "${1:-}" == "--sync-arrays" ]]; then
    update_arrays
    exit $?
fi

# ============================================================
# FUNCTION: IMPORT EXISTING COSAGS
# ============================================================

import_cosags() {

    local -a NUMBERS DIRS MADE_FILES
    local NUMBER ICM DIR NAME DEST CONFIRM

    echo
    read -r -a NUMBERS -p \
        "Which CoSAGs? (e.g. 3 24 26 122): " || return 0

    for NUMBER in "${NUMBERS[@]}"; do

        if [[ ! "$NUMBER" =~ ^[0-9]{1,4}$ ]]; then
            echo "[INVALID NUMBER] $NUMBER"
            continue
        fi

        printf -v ICM "ICM%04d" "$((10#$NUMBER))"

        DIRS=("$FINAL_BASE"/"${ICM}"_COSAG*)

        if (( ${#DIRS[@]} == 0 )); then
            echo "[NO COSAG FOUND] $ICM"
            continue
        fi

        for DIR in "${DIRS[@]}"; do

            [[ -d "$DIR" ]] || continue

            NAME=$(basename "$DIR")
            DEST="$LIST_DIR/${NAME}_lists.txt"

            echo
            echo "============================================================"
            echo "$NAME"
            echo "============================================================"

            MADE_FILES=("$DIR"/*_made_with_*.txt)

            if (( ${#MADE_FILES[@]} != 1 )); then
                echo "[WARNING] Expected one made_with file."
                echo "Found: ${#MADE_FILES[@]}"
                continue
            fi

            echo
            echo "INDIVIDUAL SAGS:"
            cat "${MADE_FILES[0]}"
            echo

            if [[ -e "$DEST" || -L "$DEST" || -e "$LIST_DIR/${NAME}_sources.tsv" || -L "$LIST_DIR/${NAME}_sources.tsv" ]]; then
                echo "[LIST ALREADY EXISTS] $DEST"
                continue
            fi

            read -r -p "Create this comparison? [Y/n]: " CONFIRM || return 0

            case "$CONFIRM" in
                ""|y|Y|yes|YES|Yes)

                    if cp -- "${MADE_FILES[0]}" "$DEST"; then
                        echo
                        echo "[CREATED]"
                        echo "  $DEST"
                    else
                        echo "[COPY FAILED] $DEST"
                    fi

                    ;;
                *)
                    echo "Skipped."
                    ;;
            esac

        done

    done
}

# ============================================================
# FUNCTION: CREATE CUSTOM COMPARISON
# ============================================================

custom_group() {

    local NAME DEST CONFIRM SAMPLE
    local -a SAMPLES UNIQUE_SAMPLES=()
    local -A SEEN=()

    echo
    read -r -p "Comparison name (e.g. comp1): " NAME || return 0

    NAME="${NAME%_lists.txt}"

    if [[ ! "$NAME" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]]; then
        echo "Invalid comparison name."
        return 0
    fi

    DEST="$LIST_DIR/${NAME}_lists.txt"

    if [[ -e "$DEST" || -L "$DEST" || -e "$LIST_DIR/${NAME}_sources.tsv" || -L "$LIST_DIR/${NAME}_sources.tsv" ]]; then
        echo "[LIST ALREADY EXISTS] $DEST"
        return 0
    fi

    echo
    echo "Enter all sample IDs separated by spaces."
    echo

    read -r -a SAMPLES -p "Samples: " || return 0

    # Remove duplicated IDs

    for SAMPLE in "${SAMPLES[@]}"; do

        if [[ ! "$SAMPLE" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ || "$SAMPLE" == *"_to_"* ]]; then
            echo "[INVALID SAMPLE] $SAMPLE"
            return 0
        fi

        [[ ${SEEN[$SAMPLE]+x} ]] && continue

        SEEN[$SAMPLE]=1
        UNIQUE_SAMPLES+=("$SAMPLE")

    done

    if (( ${#UNIQUE_SAMPLES[@]} < 2 )); then
        echo "ERROR: At least two different samples are required."
        return 0
    fi

    echo
    echo "COMPARISON: $NAME"
    echo "------------------------------------------------------------"

    printf '  %s\n' "${UNIQUE_SAMPLES[@]}"

    echo
    echo "Number of samples: ${#UNIQUE_SAMPLES[@]}"
    echo "Output: $DEST"
    echo

    read -r -p "Create this comparison? [Y/n]: " CONFIRM || return 0

    case "$CONFIRM" in
        ""|y|Y|yes|YES|Yes)

            if printf '%s\n' "${UNIQUE_SAMPLES[@]}" > "$DEST"; then
                echo
                echo "[CREATED]"
                echo "  $DEST"
            else
                echo "[WRITE FAILED] $DEST"
            fi

            ;;
        *)
            echo "Cancelled."
            ;;
    esac
}


# ============================================================
# FUNCTION: IMPORT EXTERNAL GENOMES FROM ONE FOLDER
# ============================================================

external_group() {
    local NAME DEST MANIFEST FOLDER DEFAULT_NAME FILE SAMPLE CONFIRM TMP N OLD I
    local -a SAMPLES=() SOURCES=()
    local -A SEEN=()

    echo
    echo "Each folder represents one comparison group."
    echo "All nucleotide FASTAs directly inside the folder will be included."
    read -r -p "Full path to the genome folder: " FOLDER || return 0
    [[ -n "$FOLDER" ]] || { echo "No folder provided."; return 0; }

    # Expand only a leading ~/; never evaluate shell expressions.
    if [[ "$FOLDER" == "~" ]]; then
        FOLDER="$HOME"
    elif [[ "$FOLDER" == "~/"* ]]; then
        FOLDER="$HOME/${FOLDER:2}"
    fi
    if [[ ! -d "$FOLDER" || ! -r "$FOLDER" || ! -x "$FOLDER" ]]; then
        echo "[DIRECTORY NOT ACCESSIBLE] $FOLDER"
        return 0
    fi
    FOLDER=$(cd -- "$FOLDER" && pwd -P) || return 0
    echo "[DIRECTORY FOUND] $FOLDER"

    DEFAULT_NAME=$(basename -- "$FOLDER")
    read -r -p "Comparison name [$DEFAULT_NAME]: " NAME || return 0
    NAME="${NAME:-$DEFAULT_NAME}"
    NAME="${NAME%_lists.txt}"
    if [[ ! "$NAME" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]]; then
        echo "[INVALID COMPARISON NAME] $NAME"
        return 0
    fi
    DEST="$LIST_DIR/${NAME}_lists.txt"
    MANIFEST="$LIST_DIR/${NAME}_sources.tsv"
    if [[ -e "$DEST" || -e "$MANIFEST" || -L "$DEST" || -L "$MANIFEST" ]]; then
        echo "[COMPARISON ALREADY EXISTS] $NAME"
        return 0
    fi

    echo
    echo "Searching for nucleotide FASTA files (non-recursive)..."
    for FILE in "$FOLDER"/*; do
        [[ -f "$FILE" ]] || continue
        case "${FILE,,}" in
            *.fasta|*.fa|*.fna|*.fasta.gz|*.fa.gz|*.fna.gz) ;;
            *) continue ;;
        esac
        SAMPLE=$(basename -- "$FILE")
        if [[ "${SAMPLE,,}" == *.gz ]]; then SAMPLE="${SAMPLE%.*}"; fi
        SAMPLE="${SAMPLE%.*}"
        if [[ ! "$SAMPLE" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ || "$SAMPLE" == *"_to_"* ||
              "$FILE" == *
# ============================================================

while true; do

    echo
    echo "============================================================"
    echo "BUILD ANI COMPARISON LISTS"
    echo "============================================================"
    echo
    echo "  1) Existing CoSAG"
    echo "     From: ${FINAL_BASE}/ICMXXXX*"
    echo "  2) Custom grouping of curated SAGs"
    echo "     From: ${CURATED}/"
    echo "  3) External genomes (import all FASTAs from a folder)"
    echo "     Provide your own genome directory; curated SAGs are not required."
    echo "  4) Finish and update SLURM arrays"
    echo

    read -r -p "Select [1/2/3/4]: " OPTION || break

    case "$OPTION" in

        1)
            import_cosags
            ;;

        2)
            custom_group
            ;;

        3)
            external_group
            ;;

        4|q|Q|exit|"")
            break
            ;;

        *)
            echo "Invalid option."
            ;;

    esac

done

# ============================================================
# FINAL REPORT
# ============================================================

FILES=("$LIST_DIR"/*_lists.txt)

echo
echo "============================================================"
echo "COMPARISON LISTS"
echo "============================================================"
echo

printf "%-55s %10s\n" "COMPARISON" "SAMPLES"
printf '%s\n' "-------------------------------------------------------------------"

for FILE in "${FILES[@]}"; do

    N=$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "$FILE")

    printf "%-55s %10s\n" \
        "$(basename "$FILE")" "$N"

done

echo
echo "Total comparisons: ${#FILES[@]}"

update_arrays

\t'* || "$FILE" == *
# ============================================================

while true; do

    echo
    echo "============================================================"
    echo "BUILD ANI COMPARISON LISTS"
    echo "============================================================"
    echo
    echo "  1) Existing CoSAG"
    echo "  2) Custom grouping"
    echo "  3) Finish and update SLURM arrays"
    echo

    read -r -p "Select [1/2/3]: " OPTION || break

    case "$OPTION" in

        1)
            import_cosags
            ;;

        2)
            custom_group
            ;;

        3|q|Q|exit|"")
            break
            ;;

        *)
            echo "Invalid option."
            ;;

    esac

done

# ============================================================
# FINAL REPORT
# ============================================================

FILES=("$LIST_DIR"/*_lists.txt)

echo
echo "============================================================"
echo "COMPARISON LISTS"
echo "============================================================"
echo

printf "%-55s %10s\n" "COMPARISON" "SAMPLES"
printf '%s\n' "-------------------------------------------------------------------"

for FILE in "${FILES[@]}"; do

    N=$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "$FILE")

    printf "%-55s %10s\n" \
        "$(basename "$FILE")" "$N"

done

echo
echo "Total comparisons: ${#FILES[@]}"

update_arrays

\n'* || "$FILE" == *
# ============================================================

while true; do

    echo
    echo "============================================================"
    echo "BUILD ANI COMPARISON LISTS"
    echo "============================================================"
    echo
    echo "  1) Existing CoSAG"
    echo "  2) Custom grouping"
    echo "  3) Finish and update SLURM arrays"
    echo

    read -r -p "Select [1/2/3]: " OPTION || break

    case "$OPTION" in

        1)
            import_cosags
            ;;

        2)
            custom_group
            ;;

        3|q|Q|exit|"")
            break
            ;;

        *)
            echo "Invalid option."
            ;;

    esac

done

# ============================================================
# FINAL REPORT
# ============================================================

FILES=("$LIST_DIR"/*_lists.txt)

echo
echo "============================================================"
echo "COMPARISON LISTS"
echo "============================================================"
echo

printf "%-55s %10s\n" "COMPARISON" "SAMPLES"
printf '%s\n' "-------------------------------------------------------------------"

for FILE in "${FILES[@]}"; do

    N=$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "$FILE")

    printf "%-55s %10s\n" \
        "$(basename "$FILE")" "$N"

done

echo
echo "Total comparisons: ${#FILES[@]}"

update_arrays

\r'* ]]; then
            echo "[INVALID SAMPLE NAME OR PATH] $FILE"
            echo "Rename the file or folder before importing."
            return 0
        fi
        if [[ ${SEEN[$SAMPLE]+x} ]]; then
            echo "[DUPLICATE SAMPLE ID] $SAMPLE"
            return 0
        fi
        for OLD in "${SOURCES[@]}"; do
            if [[ "$FILE" -ef "$OLD" ]]; then
                echo "[SAME SOURCE FILE USED TWICE] $FILE"
                return 0
            fi
        done
        echo "  Validating $SAMPLE ..."
        if ! ani_validate_fasta "$FILE"; then
            echo "[INVALID OR UNREADABLE NUCLEOTIDE FASTA] $FILE"
            echo "No list has been created. Correct the input folder and retry."
            return 0
        fi
        SEEN[$SAMPLE]=1
        SAMPLES+=("$SAMPLE")
        SOURCES+=("$FILE")
    done

    N=${#SAMPLES[@]}
    if (( N < 2 )); then
        echo "ERROR: At least two nucleotide FASTA files are required."
        return 0
    fi

    echo
    printf '%-30s %s\n' "SAMPLE ID" "SOURCE FILE"
    echo "------------------------------------------------------------"
    for I in "${!SAMPLES[@]}"; do
        printf '%-30s %s\n' "${SAMPLES[$I]}" "${SOURCES[$I]}"
    done
    echo
    echo "Genomes found: $N"
    echo "BLAST comparisons per mer (including self): $((N*N))"
    echo "Non-self comparisons per mer: $((N*(N-1)))"
    echo "Total BLAST comparisons (4 mers): $((4*N*N))"
    echo "Original genomes will not be modified."
    read -r -p "Import all these genomes? [Y/n]: " CONFIRM || return 0
    case "$CONFIRM" in ""|y|Y|yes|YES|Yes) ;; *) echo "Cancelled."; return 0 ;; esac

    # Publish both files only after successful validation and confirmation.
    TMP=$(mktemp -d "$LIST_DIR/.external.XXXXXX") || return 0
    if ! printf '%s\n' "${SAMPLES[@]}" > "$TMP/list"; then
        rm -rf -- "$TMP"; echo "[WRITE FAILED] $DEST"; return 0
    fi
    if ! (
        for I in "${!SAMPLES[@]}"; do
            printf '%s\t%s\n' "${SAMPLES[$I]}" "${SOURCES[$I]}" || exit 1
        done
    ) > "$TMP/sources"; then
        rm -rf -- "$TMP"; echo "[WRITE FAILED] $MANIFEST"; return 0
    fi
    if ! ln -- "$TMP/sources" "$MANIFEST"; then
        rm -rf -- "$TMP"; echo "[WRITE FAILED] $MANIFEST"; return 0
    fi
    if ! ln -- "$TMP/list" "$DEST"; then
        rm -f -- "$MANIFEST"
        rm -rf -- "$TMP"; echo "[WRITE FAILED] $DEST"; return 0
    fi
    rm -rf -- "$TMP"
    echo "[LIST CREATED] $DEST"
    echo "[SOURCE MANIFEST CREATED] $MANIFEST"
    echo "[READY FOR STAGING WITH scripts/0.2-needed_scaffolds.sh]"
}

# ============================================================
# MAIN MENU
# ============================================================

while true; do

    echo
    echo "============================================================"
    echo "BUILD ANI COMPARISON LISTS"
    echo "============================================================"
    echo
    echo "  1) Existing CoSAG"
    echo "  2) Custom grouping"
    echo "  3) Finish and update SLURM arrays"
    echo

    read -r -p "Select [1/2/3]: " OPTION || break

    case "$OPTION" in

        1)
            import_cosags
            ;;

        2)
            custom_group
            ;;

        3|q|Q|exit|"")
            break
            ;;

        *)
            echo "Invalid option."
            ;;

    esac

done

# ============================================================
# FINAL REPORT
# ============================================================

FILES=("$LIST_DIR"/*_lists.txt)

echo
echo "============================================================"
echo "COMPARISON LISTS"
echo "============================================================"
echo

printf "%-55s %10s\n" "COMPARISON" "SAMPLES"
printf '%s\n' "-------------------------------------------------------------------"

for FILE in "${FILES[@]}"; do

    N=$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "$FILE")

    printf "%-55s %10s\n" \
        "$(basename "$FILE")" "$N"

done

echo
echo "Total comparisons: ${#FILES[@]}"

update_arrays

