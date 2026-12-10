#!/usr/bin/env bash
# Shared list validation and deterministic array selection. Source from project root.
ani_samples() {
    awk '
        { sub(/\r$/, ""); gsub(/^[[:space:]]+|[[:space:]]+$/, "") }
        !length($0) || /^#/ { next }
        $0 !~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/ || index($0, "_to_") {
            print "ERROR: invalid or reserved sample ID: " $0 > "/dev/stderr"; bad=1; next
        }
        seen[$0]++ {
            print "ERROR: duplicate sample ID: " $0 > "/dev/stderr"; bad=1; next
        }
        { print; n++ }
        END { if (n < 2) { print "ERROR: need >=2 samples" > "/dev/stderr"; bad=1 }; exit bad }
    ' "$1"
}
ani_array_list() {
    local LC_ALL=C
    local -a lists
    shopt -s nullglob
    lists=(lists/*_lists.txt)
    local task_id="${SLURM_ARRAY_TASK_ID:-}"
    if [[ ! "$task_id" =~ ^[1-9][0-9]*$ ]] || (( task_id > ${#lists[@]} )); then
        echo "ERROR: invalid SLURM array task: $task_id" >&2
        return 1
    fi
    printf '%s\n' "${lists[task_id-1]}"
}
