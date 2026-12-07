#!/usr/bin/env bash
# Check that equal coordinate/strand keys retain their input order.
set -euo pipefail
export LC_ALL=C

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

work=$(mktemp -d "${TMPDIR:-/tmp}/mpisort-stability.XXXXXXXX")
success=0
cleanup() {
    if [[ $success == 1 && $keep != 1 ]]; then
        rm -rf -- "$work"
    else
        printf 'Outputs and logs retained in %s\n' "$work" >&2
    fi
}
trap cleanup EXIT

# Four interleaved keys, with unique names identifying original input order.
awk 'BEGIN {
    print "@HD\tVN:1.6\tSO:unsorted"
    print "@SQ\tSN:chr1\tLN:1000000"
    for (i = 0; i < 12000; i++) {
        flag = (i % 4 >= 2) ? 16 : 0
        pos = (i % 2 == 0) ? 100 : 200
        printf "read%05d\t%d\tchr1\t%d\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", i, flag, pos
    }
}' > "$work/input.sam"

# Sorting by key and then by the original sequence gives the expected stable order.
awk -F '\t' '!/^@/ { print $3, $4, int($2 / 16) % 2, $1 }' "$work/input.sam" |
    sort -k1,1 -k2,2n -k3,3n -k4,4 > "$work/expected"

for rank in "${ranks[@]}"; do
    out="$work/rank-$rank"
    mkdir "$out"
    printf 'RUN coordinate stability, %s rank(s)\n' "$rank"
    if ! timeout "$limit" "$launcher" "${mpi_args[@]}" -n "$rank" \
        "$binary" "$work/input.sam" "$out" -q 0 -s > "$work/rank-$rank.log" 2>&1; then
        printf 'FAIL coordinate stability, %s rank(s); see %s\n' "$rank" "$work/rank-$rank.log" >&2
        exit 1
    fi
    [[ -f $out/chr1.sam ]] || { printf 'FAIL: missing %s/chr1.sam\n' "$out" >&2; exit 1; }
    awk -F '\t' '!/^@/ { print $3, $4, int($2 / 16) % 2, $1 }' "$out/chr1.sam" > "$work/actual"
    if ! cmp -s "$work/expected" "$work/actual"; then
        printf 'FAIL coordinate stability or record preservation, %s rank(s)\n' "$rank" >&2
        exit 1
    fi
    printf 'PASS coordinate stability, %s rank(s)\n' "$rank"
done
success=1
printf 'All coordinate stability checks passed.\n'
