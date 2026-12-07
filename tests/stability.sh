#!/usr/bin/env bash
# Check that equal coordinate/strand and name-derived keys retain input order.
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

# read1/other1 and read2/other2 are distinct names with the same
# name-derived keys. ZI tags distinguish records with repeated names.
awk 'BEGIN {
    print "@HD\tVN:1.6\tSO:unsorted"
    print "@SQ\tSN:chr1\tLN:1000000"
    names[0] = "read1"; names[1] = "read2"
    names[2] = "other1"; names[3] = "other2"
    for (i = 0; i < 12000; i++) {
        printf "%s\t0\tchr1\t%d\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tZI:i:%d\n", names[i % 4], 100 + i % 3, i
    }
}' > "$work/name-input.sam"

# For these names, the suffix is the name-derived key; the ZI tag is the
# original input position. Compare full records to also detect data loss.
awk -F '\t' 'BEGIN { OFS = "\t" } !/^@/ {
    print substr($1, length($1), 1), substr($12, 6), $0
}' "$work/name-input.sam" | sort -t $'\t' -k1,1n -k2,2n |
    cut -f3- > "$work/name-expected"

for rank in "${ranks[@]}"; do
    out="$work/name-rank-$rank"
    mkdir "$out"
    printf 'RUN name stability, %s rank(s)\n' "$rank"
    if ! timeout "$limit" "$launcher" "${mpi_args[@]}" -n "$rank" \
        "$binary" "$work/name-input.sam" "$out" -q 0 -n -s > "$work/name-rank-$rank.log" 2>&1; then
        printf 'FAIL name stability, %s rank(s); see %s\n' "$rank" "$work/name-rank-$rank.log" >&2
        exit 1
    fi
    [[ -f $out/chr1.sam ]] || { printf 'FAIL: missing %s/chr1.sam\n' "$out" >&2; exit 1; }
    awk '!/^@/' "$out/chr1.sam" > "$work/name-actual"
    if ! cmp -s "$work/name-expected" "$work/name-actual"; then
        printf 'FAIL name stability or record preservation, %s rank(s)\n' "$rank" >&2
        exit 1
    fi
    printf 'PASS name stability, %s rank(s)\n' "$rank"
done
success=1
printf 'All coordinate and name stability checks passed.\n'
