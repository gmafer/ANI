
#!/usr/bin/env bash

set -uo pipefail
shopt -s nullglob

# ============================================================
# DIRECTORIES
# ============================================================

cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1

FINAL_BASE="/mnt/cold02/bio/massanalab2/02-PROCESSED_DATA/SAGs_curated/SAGs_FINAL_GENOMES"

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

            if [[ -e "$DEST" ]]; then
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

    if [[ -e "$DEST" ]]; then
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

