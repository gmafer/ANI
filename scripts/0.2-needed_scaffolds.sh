
#!/usr/bin/env bash

set -o pipefail
shopt -s nullglob

# ============================================================
# DIRECTORIES
# ============================================================

cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1

CURATED="/mnt/cold02/bio/massanalab2/02-PROCESSED_DATA/SAGs_curated"

FINAL_BASE="${CURATED}/SAGs_FINAL_GENOMES"
SAG_BASE="${CURATED}/SAGs_INDIVIDUAL"

A_BASE="${SAG_BASE}/BL_SAGS_180508/75_david"
P_BASE="${SAG_BASE}/BL_SAGS_200915/227_Alacant"
GC_BASE="${SAG_BASE}/BL_SAGS_200915/31_Leuven"

TRANSLATION="$HOME/david_translation_SAGs_2018.txt"

LIST_DIR="lists"
OUT_BASE="data/clean/scaffolds_needed"

mkdir -p "$OUT_BASE" || exit 1

# Optional additional scaffold directories
# Separate multiple paths with a colon

IFS=: read -r -a EXTRA_BASES <<< "${ANI_EXTRA_SCAFFOLDS:-}"

# ============================================================
# FUNCTION: ADD A UNIQUE FASTA MATCH
# ============================================================

add_match() {

    local FILE="$1"
    local EXISTING

    [[ -f "$FILE" && -s "$FILE" ]] || return 0

    for EXISTING in "${MATCHES[@]}"; do
        [[ "$EXISTING" == "$FILE" ]] && return 0
    done

    MATCHES+=("$FILE")
}

# ============================================================
# FUNCTION: FIND FILTER3 FASTAS INSIDE A DIRECTORY
# ============================================================

find_fasta_in_dir() {

    local DIR="$1"
    local FILE
    local BEFORE=${#MATCHES[@]}

    [[ -d "$DIR" ]] || return 0

    # Priority 1: individual SAG clean-header scaffolds

    for FILE in "$DIR"/*_filter3_scaffolds_clean_hdr.fasta; do
        add_match "$FILE"
    done

    # Priority 2: standard filter3 scaffolds

    if (( ${#MATCHES[@]} == BEFORE )); then

        for FILE in "$DIR"/*_filter3_scaffolds.fasta; do
            add_match "$FILE"
        done

    fi

    # Priority 3: alternative header format

    if (( ${#MATCHES[@]} == BEFORE )); then

        for FILE in "$DIR"/*_filter3_scaffolds_hdr.fasta; do
            add_match "$FILE"
        done

    fi

    return 0
}

# ============================================================
# FUNCTION: SEARCH FOR SAMPLE DIRECTORY
# ============================================================

find_in_base() {

    local BASE="$1"
    local ID="$2"
    local DIR

    MATCHES=()

    # Try exact directory first

    if [[ -d "$BASE/$ID" ]]; then

        find_fasta_in_dir "$BASE/$ID"

        if (( ${#MATCHES[@]} > 0 )); then
            return 0
        fi

    fi

    # Try directories with additional suffixes

    for DIR in "$BASE/${ID}_"*; do

        [[ -d "$DIR" ]] || continue

        find_fasta_in_dir "$DIR"

    done

    return 0
}

# ============================================================
# FUNCTION: DAVID TRANSLATION
# ============================================================

find_translation() {

    local SAMPLE="$1"
    local OLD NEW ALT ALT_SHORT FILE
    local -a TRANSLATED_MATCHES=()

    MATCHES=()

    if [[ ! -r "$TRANSLATION" ]]; then
        echo "  [TRANSLATION TABLE UNAVAILABLE]"
        return 0
    fi

    while IFS=$'\t' read -r OLD NEW ALT; do

        [[ -n "$ALT" ]] || continue

        ALT_SHORT="${ALT%%_*}"

        echo "  [TRANSLATION FOUND]"
        echo "  Old code: $OLD"
        echo "  New code: $NEW"
        echo "  Searching for: $ALT_SHORT"
        echo
        echo "$ALT_SHORT"

        # Try complete translated identifier

        find_in_base "$A_BASE" "$ALT"

        # Try shortened identifier

        if (( ${#MATCHES[@]} == 0 )); then
            find_in_base "$A_BASE" "$ALT_SHORT"
        fi

        for FILE in "${MATCHES[@]}"; do
            TRANSLATED_MATCHES+=("$FILE")
        done

    done < <(

        awk -v sample="$SAMPLE" '

            function matches(code, id) {
                return (code == id || index(code, id "_") == 1)
            }

            NR > 1 {

                sub(/\r$/, "", $2)

                if (matches($1, sample)) {
                    printf "%s\t%s\t%s\n", $1, $2, $2
                }
                else if (matches($2, sample)) {
                    printf "%s\t%s\t%s\n", $1, $2, $1
                }
            }

        ' "$TRANSLATION"

    )

    MATCHES=()

    for FILE in "${TRANSLATED_MATCHES[@]}"; do
        add_match "$FILE"
    done

    return 0
}

# ============================================================
# FUNCTION: SEARCH ADDITIONAL DIRECTORIES
# ============================================================

find_extra() {

    local SAMPLE="$1"
    local BASE FILE

    for BASE in "${EXTRA_BASES[@]}"; do

        [[ -d "$BASE" ]] || continue

        while IFS= read -r -d '' FILE; do

            add_match "$FILE"

        done < <(

            find "$BASE" -maxdepth 2 \
                \( -type f -o -type l \) \
                \( \
                    -name "${SAMPLE}_filter3_scaffolds.fasta" \
                    -o -name "${SAMPLE}_filter3_scaffolds_clean_hdr.fasta" \
                    -o -name "${SAMPLE}_filter3_scaffolds_hdr.fasta" \
                \) -print0

        )

    done

    return 0
}

# ============================================================
# FUNCTION: RESOLVE ANY SAMPLE
# ============================================================

resolve_sample() {

    local SAMPLE="$1"
    local ICM

    MATCHES=()

    case "$SAMPLE" in

        GC*)

            find_in_base "$GC_BASE" "$SAMPLE"

            ;;

        A*)

            find_in_base "$A_BASE" "$SAMPLE"

            # Only translate if original FASTA was not found

            if (( ${#MATCHES[@]} == 0 )); then
                find_translation "$SAMPLE"
            fi

            ;;

        P*)

            find_in_base "$P_BASE" "$SAMPLE"

            ;;

        ICM*)

            # Full genome name or shortened ICM identifier

            ICM="$SAMPLE"

            if [[ "$SAMPLE" =~ ^ICM([0-9]{1,4})$ ]]; then

                printf -v ICM "ICM%04d" \
                    "$((10#${BASH_REMATCH[1]}))"

            fi

            find_in_base "$FINAL_BASE" "$ICM"

            ;;

    esac

    # Search additional directories if not found

    if (( ${#MATCHES[@]} == 0 )); then
        find_extra "$SAMPLE"
    fi

    return 0
}

# ============================================================
# FIND COMPARISON LISTS
# ============================================================

LIST_FILES=("$LIST_DIR"/*_lists.txt)

if (( ${#LIST_FILES[@]} == 0 )); then

    echo "ERROR: No comparison lists found in $LIST_DIR"
    echo "Run scripts/0.1-build_lists.sh first."

    exit 1

fi

TOTAL_GROUPS=${#LIST_FILES[@]}
SUCCESS_GROUPS=0
FAILED_GROUPS=0
TOTAL_COPIED=0

FAILED_NAMES=()

echo
echo "============================================================"
echo "PREPARING FILTER3 SCAFFOLDS"
echo "============================================================"
echo
echo "Comparisons found: $TOTAL_GROUPS"

# ============================================================
# PROCESS EACH COMPARISON
# ============================================================

for LIST in "${LIST_FILES[@]}"; do

    NAME=$(basename "$LIST" _lists.txt)

    OUT_DIR="$OUT_BASE/${NAME}_scaffolds"

    echo
    echo "============================================================"
    echo "$NAME"
    echo "============================================================"
    echo
    echo "List: $LIST"
    echo "Output: $OUT_DIR"

    # Read sample IDs

    mapfile -t SAMPLES < <(

        awk '
            {
                sub(/\r$/, "", $0)
            }

            NF && $1 !~ /^#/ {
                gsub(/^[[:space:]]+|[[:space:]]+$/, "", $0)
                print $0
            }
        ' "$LIST"

    )

    SOURCES=()
    DEST_NAMES=()

    declare -A SEEN=()
    declare -A USED_PATHS=()
    declare -A EXPECTED=()

    MISSING=0

    echo
    echo "Number of samples: ${#SAMPLES[@]}"
    echo
    echo "SEARCHING FOR SCAFFOLDS:"
    echo "------------------------------------------------------------"

    # ========================================================
    # RESOLVE ALL SAMPLES BEFORE COPYING
    # ========================================================

    for SAMPLE in "${SAMPLES[@]}"; do

        echo
        echo "$SAMPLE"

        if [[ ! "$SAMPLE" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ || "$SAMPLE" == *"_to_"* ]]; then

            echo "  [INVALID SAMPLE ID]"
            ((MISSING++))
            continue

        fi

        if [[ ${SEEN[$SAMPLE]+x} ]]; then

            echo "  [DUPLICATED SAMPLE]"
            ((MISSING++))
            continue

        fi

        SEEN[$SAMPLE]=1

        resolve_sample "$SAMPLE"

        if (( ${#MATCHES[@]} == 0 )); then

            echo "  [FILTER3 SCAFFOLDS NOT FOUND]"
            ((MISSING++))
            continue

        elif (( ${#MATCHES[@]} > 1 )); then

            echo "  [AMBIGUOUS - MULTIPLE FASTAS FOUND]"

            printf '  %s\n' "${MATCHES[@]}"

            ((MISSING++))
            continue

        fi

        SRC="${MATCHES[0]}"

        echo "  $SRC"

        # Prevent comparing the same source FASTA against itself

        if [[ ${USED_PATHS[$SRC]+x} ]]; then

            echo "  [SOURCE FASTA ALREADY USED IN THIS COMPARISON]"
            ((MISSING++))
            continue

        fi

        USED_PATHS[$SRC]=1

        DEST_NAME="${SAMPLE}_filter3_scaffolds.fasta"

        SOURCES+=("$SRC")
        DEST_NAMES+=("$DEST_NAME")

        EXPECTED[$DEST_NAME]=1

    done

    # ========================================================
    # CHECK COMPARISON COMPLETENESS
    # ========================================================

    if (( MISSING > 0 || ${#SOURCES[@]} < 2 )); then

        echo
        echo "[COMPARISON INCOMPLETE - SKIPPED]"
        echo "  FASTAs found: ${#SOURCES[@]}"
        echo "  Problematic samples: $MISSING"
        echo "  Existing output, if any, has not been changed."

        FAILED_NAMES+=("$NAME")
        ((FAILED_GROUPS++))

        continue

    fi

    # ========================================================
    # CHECK FOR OLD / UNEXPECTED FASTAS
    # ========================================================

    STALE=0

    for FILE in "$OUT_DIR"/*.fasta \
                "$OUT_DIR"/*.fa \
                "$OUT_DIR"/*.fna; do

        [[ -f "$FILE" ]] || continue

        FILE_NAME=$(basename "$FILE")

        if [[ ! ${EXPECTED[$FILE_NAME]+x} ]]; then

            echo
            echo "  [UNEXPECTED EXISTING FASTA]"
            echo "  $FILE"

            STALE=1

        fi

    done

    if (( STALE > 0 )); then

        echo
        echo "[COMPARISON SKIPPED]"
        echo "Review the unexpected FASTAs before rerunning."

        FAILED_NAMES+=("$NAME")
        ((FAILED_GROUPS++))

        continue

    fi

    # ========================================================
    # COPY FILTER3 SCAFFOLDS
    # ========================================================

    if ! mkdir -p "$OUT_DIR"; then

        echo "[CANNOT CREATE OUTPUT DIRECTORY]"

        FAILED_NAMES+=("$NAME")
        ((FAILED_GROUPS++))

        continue

    fi

    echo
    echo "COPYING SCAFFOLDS:"
    echo "------------------------------------------------------------"

    COPY_ERRORS=0

    for I in "${!SOURCES[@]}"; do

        SRC="${SOURCES[$I]}"
        DEST="$OUT_DIR/${DEST_NAMES[$I]}"

        if [[ "$SRC" -ef "$DEST" ]]; then

            echo "  [ALREADY IN PLACE] ${DEST_NAMES[$I]}"

        elif cp -- "$SRC" "$DEST"; then

            echo "  [COPIED] ${DEST_NAMES[$I]}"

            ((TOTAL_COPIED++))

        else

            echo "  [COPY FAILED] ${DEST_NAMES[$I]}"

            ((COPY_ERRORS++))

        fi

    done

    if (( COPY_ERRORS == 0 )); then

        echo
        echo "[COMPARISON READY]"

        ((SUCCESS_GROUPS++))

    else

        echo
        echo "[COMPARISON FAILED]"

        FAILED_NAMES+=("$NAME")
        ((FAILED_GROUPS++))

    fi

done

# ============================================================
# FINAL REPORT
# ============================================================

echo
echo "============================================================"
echo "FINAL REPORT"
echo "============================================================"
echo

printf "%-30s %s\n" "Total comparisons:" "$TOTAL_GROUPS"
printf "%-30s %s\n" "Successful comparisons:" "$SUCCESS_GROUPS"
printf "%-30s %s\n" "Failed comparisons:" "$FAILED_GROUPS"
printf "%-30s %s\n" "Total FASTAs copied:" "$TOTAL_COPIED"

echo
echo "Output directory:"
echo "  $OUT_BASE"

# ============================================================
# REPORT FAILED COMPARISONS
# ============================================================

if (( FAILED_GROUPS > 0 )); then

    echo
    echo "FAILED COMPARISONS:"
    echo "------------------------------------------------------------"

    printf '  %s\n' "${FAILED_NAMES[@]}"

    echo
    echo "WARNING: Not all comparisons are ready."
    echo "Resolve the missing samples before submitting ANI jobs."

    exit 1

fi

# ============================================================
# UPDATE ARRAYS AGAIN
# ============================================================

if [[ -f scripts/0.1-build_lists.sh ]]; then

    bash scripts/0.1-build_lists.sh --sync-arrays || exit 1

fi

echo
echo "============================================================"
echo "ALL COMPARISONS READY FOR ANI"
echo "============================================================"
echo

