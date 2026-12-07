#!/usr/bin/env bash
# Short SAM headers can expand when compressed into BGZF blocks.
set -euo pipefail
export LC_ALL=C
shopt -s nullglob

root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
binary=${MPISORT:-"$root/src/mpiSORT"}
launcher=${MPIRUN:-mpirun}
read -r -a mpi_args <<< "${MPI_ARGS:-}"
read -r -a ranks <<< "${RANKS:-1 2 4 8}"
limit=${TIMEOUT:-300}
keep=${KEEP:-0}

[[ -x $binary ]] || { printf 'Build mpiSORT first: %s\n' "$binary" >&2; exit 1; }
command -v "$launcher" >/dev/null || { printf 'MPI launcher not found: %s\n' "$launcher" >&2; exit 1; }
[[ $limit =~ ^[1-9][0-9]*$ ]] || { printf 'TIMEOUT must be a positive integer\n' >&2; exit 1; }
for rank in "${ranks[@]}"; do
    [[ $rank =~ ^[1-9][0-9]*$ ]] || { printf 'Invalid rank count: %s\n' "$rank" >&2; exit 1; }
done

work=$(mktemp -d "${TMPDIR:-/tmp}/mpisort-bgzf-header.XXXXXXXX")
success=0
cleanup() {
    if [[ $success == 1 && $keep != 1 ]]; then
        rm -rf -- "$work"
    else
        printf 'Outputs and logs retained in %s\n' "$work" >&2
    fi
}
trap cleanup EXIT

awk 'BEGIN {
    print "@HD\tVN:1.6\tSO:unsorted"
    print "@SQ\tSN:chr1\tLN:1000000"
    for (i = 0; i < 600; i++) {
        name = sprintf("pair%05d", i)
        if (i % 3 == 0) {
            printf "%s\t99\tchr1\t%d\t60\t10M\t=\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i, 150+i
            printf "%s\t147\tchr1\t%d\t60\t10M\t=\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 150+i, 100+i
        } else if (i % 3 == 1) {
            printf "%s\t73\tchr1\t%d\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i
            printf "%s\t133\t*\t0\t0\t*\tchr1\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i
        } else {
            printf "%s\t77\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
            printf "%s\t141\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
        }
    }
}' > "$work/input.sam"
awk '!/^@/' "$work/input.sam" | sort > "$work/expected"

for mode in normal uniq; do
    for rank in "${ranks[@]}"; do
        out="$work/$mode-$rank"
        mkdir "$out"
        args=(-p -q 0)
        [[ $mode == uniq ]] && args+=(-u chr1)
        printf 'RUN BGZF short header, %s, %s rank(s)\n' "$mode" "$rank"
        if ! timeout "$limit" "$launcher" "${mpi_args[@]}" -n "$rank" \
            "$binary" "$work/input.sam" "$out" "${args[@]}" > "$out.log" 2>&1; then
            printf 'FAIL BGZF short header, %s, %s rank(s); see %s.log\n' "$mode" "$rank" "$out" >&2
            exit 1
        fi
        files=("$out"/*.gz)
        ((${#files[@]} > 0)) || { printf 'FAIL: no BGZF outputs in %s\n' "$out" >&2; exit 1; }
        : > "$work/records"
        for file in "${files[@]}"; do
            gzip -cd -- "$file" | awk '!/^@/' >> "$work/records"
        done
        sort "$work/records" > "$work/actual"
        cmp -s "$work/expected" "$work/actual" || {
            printf 'FAIL BGZF record preservation, %s, %s rank(s)\n' "$mode" "$rank" >&2; exit 1;
        }
        printf 'PASS BGZF short header, %s, %s rank(s)\n' "$mode" "$rank"
    done
done
success=1
printf 'All BGZF short-header checks passed.\n'
