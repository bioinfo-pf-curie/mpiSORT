#!/usr/bin/env bash
# Check paired-end classification and preservation in SAM and BGZF output.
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

work=$(mktemp -d "${TMPDIR:-/tmp}/mpisort-paired-edges.XXXXXXXX")
success=0
cleanup() {
    if [[ $success == 1 && $keep != 1 ]]; then
        rm -rf -- "$work"
    else
        printf 'Outputs and logs retained in %s\n' "$work" >&2
    fi
}
trap cleanup EXIT

# Four classes: concordant, interchromosomal, one mate unmapped, and both
# unmapped. Unique pair names allow exact record-preservation comparisons.
awk 'BEGIN {
    print "@HD\tVN:1.6\tSO:unsorted"
    print "@SQ\tSN:chr1\tLN:1000000"
    print "@SQ\tSN:chr2\tLN:1000000"
    for (i = 0; i < 1200; i++) {
        name = sprintf("pair%05d", i)
        if (i % 4 == 0) {
            printf "%s\t99\tchr1\t%d\t60\t10M\t=\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i, 150+i
            printf "%s\t147\tchr1\t%d\t60\t10M\t=\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 150+i, 100+i
        } else if (i % 4 == 1) {
            printf "%s\t65\tchr1\t%d\t60\t10M\tchr2\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i, 200+i
            printf "%s\t129\tchr2\t%d\t60\t10M\tchr1\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 200+i, 100+i
        } else if (i % 4 == 2) {
            printf "%s\t73\tchr1\t%d\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i
            printf "%s\t133\t*\t0\t0\t*\tchr1\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i
        } else {
            printf "%s\t77\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
            printf "%s\t141\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
        }
    }
}' > "$work/normal.sam"

# -u expects chromosome-specific input; add supplementary alignments.
awk -F '\t' '/^@/ || $3 == "chr1" || $3 == "*"' "$work/normal.sam" > "$work/uniq.sam"
awk 'BEGIN {
    for (i = 0; i < 300; i++)
        printf "supp%05d\t2113\tchr1\t%d\t60\t10M\tchr2\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", i, 2000+i, 3000+i
}' >> "$work/uniq.sam"

for mode in normal uniq; do
    input="$work/$mode.sam"
    awk '!/^@/' "$input" | sort > "$work/$mode.expected"
    for format in sam bgzf; do
        for rank in "${ranks[@]}"; do
            label="$mode-$format-$rank"
            out="$work/$label"
            mkdir "$out"
            args=(-p -q 0)
            [[ $mode == uniq ]] && args+=(-u chr1)
            if [[ $format == sam ]]; then args+=(-s); ext=sam; else ext=gz; fi
            printf 'RUN paired edge cases, %s\n' "$label"
            if ! timeout "$limit" "$launcher" "${mpi_args[@]}" -n "$rank" \
                "$binary" "$input" "$out" "${args[@]}" > "$work/$label.log" 2>&1; then
                printf 'FAIL paired edge cases, %s; see %s\n' "$label" "$work/$label.log" >&2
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
                if [[ $mode == uniq ]]; then
                    [[ $stem == chr1 ]] || { printf 'FAIL %s: unexpected output %s\n' "$label" "$stem" >&2; exit 1; }
                else
                    awk -F '\t' -v output="$stem" '
                        !/^@/ {
                            expected = ($3 != "*") ? $3 : (($7 != "*") ? $7 : "unmapped")
                            if (output != expected) exit 1
                        }
                    ' "$work/decoded" || { printf 'FAIL %s: misclassified records in %s\n' "$label" "$stem" >&2; exit 1; }
                fi
            done
            sort "$work/records" > "$work/actual"
            cmp -s "$work/$mode.expected" "$work/actual" || {
                printf 'FAIL %s: input and output records differ\n' "$label" >&2; exit 1;
            }
            printf 'PASS paired edge cases, %s\n' "$label"
        done
    done
done
success=1
printf 'All paired edge-case checks passed.\n'
