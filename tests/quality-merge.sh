#!/usr/bin/env bash
# Check quality filtering, merged SAM contents, and mapped coordinate order.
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

work=$(mktemp -d "${TMPDIR:-/tmp}/mpisort-quality-merge.XXXXXXXX")
success=0
cleanup() {
    if [[ $success == 1 && $keep != 1 ]]; then
        rm -rf -- "$work"
    else
        printf 'Outputs and logs retained in %s\n' "$work" >&2
    fi
}
trap cleanup EXIT

for type in single paired; do
    awk -v type="$type" 'BEGIN {
        print "@HD\tVN:1.6\tSO:unsorted"
        print "@SQ\tSN:chr1\tLN:1000000"
        print "@SQ\tSN:chr2\tLN:1000000"
        for (i = 0; i < 1200; i++) {
            name = sprintf("read%05d", i)
            mapq = 10 + 10 * (int(i / 4) % 4)
            if (type == "single") {
                if (i % 4 == 3)
                    printf "%s\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
                else
                    printf "%s\t%d\tchr%d\t%d\t%d\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
                           name, 16 * (i % 2), 1 + (i % 2), 100+i, mapq
            } else if (i % 4 == 0) {
                printf "%s\t99\tchr1\t%d\t%d\t10M\t=\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i, mapq, 150+i
                printf "%s\t147\tchr1\t%d\t%d\t10M\t=\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 150+i, mapq, 100+i
            } else if (i % 4 == 1) {
                printf "%s\t65\tchr1\t%d\t%d\t10M\tchr2\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i, mapq, 200+i
                printf "%s\t129\tchr2\t%d\t%d\t10M\tchr1\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 200+i, mapq, 100+i
            } else if (i % 4 == 2) {
                printf "%s\t73\tchr1\t%d\t%d\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i, mapq
                printf "%s\t133\t*\t0\t0\t*\tchr1\t%d\t0\tACGTACGTAC\tIIIIIIIIII\n", name, 100+i
            } else {
                printf "%s\t77\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
                printf "%s\t141\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n", name
            }
        }
    }' > "$work/$type.sam"
done

for type in single paired; do
    for quality in 0 30; do
        # Fully unmapped records bypass filtering; one-mate-unmapped paired
        # records follow the quality threshold, as implemented by the parser.
        awk -F '\t' -v q="$quality" -v type="$type" '!/^@/ {
            fully_unmapped = ($3 == "*" && (type == "single" || $7 == "*"))
            if (fully_unmapped || $5 >= q) print
        }' "$work/$type.sam" | sort > "$work/$type-$quality.expected"
        for rank in "${ranks[@]}"; do
            for mode in separate merged; do
                label="$type-$quality-$rank-$mode"
                out="$work/$label"
                mkdir "$out"
                args=(-s -q "$quality")
                [[ $type == paired ]] && args+=(-p)
                [[ $mode == merged ]] && args+=(-m)
                printf 'RUN quality and merge, %s\n' "$label"
                if ! timeout "$limit" "$launcher" "${mpi_args[@]}" -n "$rank" \
                    "$binary" "$work/$type.sam" "$out" "${args[@]}" > "$work/$label.log" 2>&1; then
                    printf 'FAIL %s; see %s\n' "$label" "$work/$label.log" >&2
                    exit 1
                fi
                files=("$out"/*.sam)
                ((${#files[@]} > 0)) || { printf 'FAIL %s: no SAM outputs\n' "$label" >&2; exit 1; }
                if [[ $mode == merged && ( ${#files[@]} != 1 || ! -f $out/${type}_sorted.sam ) ]]; then
                    printf 'FAIL %s: expected one merged SAM file\n' "$label" >&2
                    exit 1
                fi
                awk '!/^@/' "${files[@]}" | sort > "$work/$label.records"
                cmp -s "$work/$type-$quality.expected" "$work/$label.records" || {
                    printf 'FAIL %s: unexpected records\n' "$label" >&2; exit 1;
                }
                if [[ $mode == merged ]]; then
                    cmp -s "$work/$type-$quality-$rank-separate.records" "$work/$label.records" || {
                        printf 'FAIL %s: differs from separate output\n' "$label" >&2; exit 1;
                    }
                    # Check mapped records in reference/coordinate/strand order.
                    # One-mate-unmapped records can occur within a chromosome
                    # section, so this is not a strict whole-file SAM sort check.
                    awk -F '\t' '
                        /^@SQ/ {
                            for (i = 2; i <= NF; i++)
                                if ($i ~ /^SN:/) ref[substr($i, 4)] = ++count
                        }
                        !/^@/ && $3 != "*" {
                            if (!($3 in ref)) exit 1
                            chr = ref[$3]; strand = int($2 / 16) % 2
                            if (seen && (chr < prevchr || (chr == prevchr &&
                                ($4 < pos || ($4 == pos && strand < prevstrand))))) exit 1
                            prevchr = chr; pos = $4; prevstrand = strand; seen = 1
                        }
                    ' "$out/${type}_sorted.sam" || {
                        printf 'FAIL %s: mapped records are not coordinate sorted\n' "$label" >&2; exit 1;
                    }
                fi
                printf 'PASS quality and merge, %s\n' "$label"
            done
        done
    done
done
success=1
printf 'All quality and merged-output checks passed.\n'
