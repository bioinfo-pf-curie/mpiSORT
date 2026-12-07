#!/usr/bin/env bash
# Check single-end output classification and preservation in SAM and BGZF.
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

work=$(mktemp -d "${TMPDIR:-/tmp}/mpisort-single-end.XXXXXXXX")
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
    print "@SQ\tSN:chr2\tLN:1000000"
    for (i = 0; i < 2400; i++) {
        name = sprintf("read%05d", i)
        if (i % 3 == 2)
            printf "%s\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
        else
            printf "%s\t%d\tchr%d\t%d\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
                   name, (i % 2) * 16, (i % 3) + 1, 100 + (2400-i)
    }
}' > "$work/input.sam"
awk '!/^@/' "$work/input.sam" | sort > "$work/expected"

for mode in coordinate name; do
    for format in sam bgzf; do
        for rank in "${ranks[@]}"; do
            label="$mode-$format-$rank"
            out="$work/$label"
            mkdir "$out"
            args=(-q 0)
            [[ $mode == name ]] && args+=(-n)
            if [[ $format == sam ]]; then args+=(-s); ext=sam; else ext=gz; fi
            printf 'RUN single end, %s\n' "$label"
            if ! timeout "$limit" "$launcher" "${mpi_args[@]}" -n "$rank" \
                "$binary" "$work/input.sam" "$out" "${args[@]}" > "$work/$label.log" 2>&1; then
                printf 'FAIL single end, %s; see %s\n' "$label" "$work/$label.log" >&2
                exit 1
            fi
            files=("$out"/*."$ext")
            ((${#files[@]} > 0)) || { printf 'FAIL %s: no outputs\n' "$label" >&2; exit 1; }
            : > "$work/records"
            for file in "${files[@]}"; do
                stem=${file##*/}
                stem=${stem%.*}
                if [[ $format == sam ]]; then cat -- "$file" > "$work/decoded"
                else gzip -cd -- "$file" > "$work/decoded"; fi
                awk '!/^@/' "$work/decoded" >> "$work/records"
                awk -F '\t' -v output="$stem" '
                    !/^@/ {
                        expected = ($3 == "*") ? "unmapped" : $3
                        if (output != expected) exit 1
                    }
                ' "$work/decoded" || { printf 'FAIL %s: misclassified records in %s\n' "$label" "$stem" >&2; exit 1; }
                if [[ $mode == coordinate && $stem != unmapped ]]; then
                    awk -F '\t' '!/^@/ {
                        strand = int($2 / 16) % 2
                        if (seen && ($4 < pos || ($4 == pos && strand < previous))) exit 1
                        pos = $4; previous = strand; seen = 1
                    }' "$work/decoded" || { printf 'FAIL %s: unsorted %s\n' "$label" "$stem" >&2; exit 1; }
                fi
            done
            sort "$work/records" > "$work/actual"
            cmp -s "$work/expected" "$work/actual" || {
                printf 'FAIL %s: input and output records differ\n' "$label" >&2; exit 1;
            }
            printf 'PASS single end, %s\n' "$label"
        done
    done
done
success=1
printf 'All single-end checks passed.\n'
