#!/usr/bin/env bash
# Check repeatability across MPI ranks, sorting modes and output formats.
set -euo pipefail
export LC_ALL=C
shopt -s nullglob

root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
input="$root/examples/data/HCC1187C_70K_READS.sam"
binary=${MPISORT:-"$root/src/mpiSORT"}
launcher=${MPIRUN:-mpirun}
read -r -a mpi_args <<< "${MPI_ARGS:-}"
read -r -a ranks <<< "${RANKS:-1 2 4 8}"
repeats=${REPEATS:-2}
limit=${TIMEOUT:-300}
keep=${KEEP:-0}
samtools=${SAMTOOLS:-samtools}
check_samtools=${CHECK_SAMTOOLS:-1}

[[ -x $binary ]] || { printf 'Build mpiSORT first: %s\n' "$binary" >&2; exit 1; }
command -v "$launcher" >/dev/null || { printf 'MPI launcher not found: %s\n' "$launcher" >&2; exit 1; }
if [[ $check_samtools == 1 ]]; then
    command -v "$samtools" >/dev/null || {
        printf 'samtools not found: %s (or set CHECK_SAMTOOLS=0)\n' "$samtools" >&2; exit 1;
    }
fi
[[ $repeats =~ ^[1-9][0-9]*$ && $limit =~ ^[1-9][0-9]*$ ]] || {
    printf 'REPEATS and TIMEOUT must be positive integers\n' >&2; exit 1;
}
for rank in "${ranks[@]}"; do
    [[ $rank =~ ^[1-9][0-9]*$ ]] || { printf 'Invalid rank count: %s\n' "$rank" >&2; exit 1; }
done

work=$(mktemp -d "${TMPDIR:-/tmp}/mpisort-repro.XXXXXXXX")
success=0
cleanup() {
    if [[ $success == 1 && $keep != 1 ]]; then
        rm -rf -- "$work"
    else
        printf 'Outputs and logs retained in %s\n' "$work" >&2
    fi
}
trap cleanup EXIT

awk '!/^@/' "$input" | sort > "$work/expected.records"
declare -A sam_baseline
if [[ $check_samtools == 1 ]]; then
    printf 'RUN samtools coordinate and name reference sorts\n'
    "$samtools" sort -O SAM -o "$work/samtools-coordinate.sam" "$input" \
        > "$work/samtools-coordinate.log" 2>&1 || {
        printf 'FAIL samtools coordinate sort; see %s\n' "$work/samtools-coordinate.log" >&2; exit 1;
    }
    "$samtools" sort -n -O SAM -o "$work/samtools-name.sam" "$input" \
        > "$work/samtools-name.log" 2>&1 || {
        printf 'FAIL samtools name sort; see %s\n' "$work/samtools-name.log" >&2; exit 1;
    }
    for mode in coordinate name; do
        awk '!/^@/' "$work/samtools-$mode.sam" | sort > "$work/samtools-$mode.records"
        cmp -s "$work/expected.records" "$work/samtools-$mode.records" || {
            printf 'FAIL samtools %s: input and output records differ\n' "$mode" >&2; exit 1;
        }
    done
fi
for mode in coordinate name; do
    for format in sam bgzf; do
        baseline=
        unset rank_baseline
        declare -A rank_baseline
        for rank in "${ranks[@]}"; do
            for ((repeat=1; repeat<=repeats; repeat++)); do
                label="${mode}-${format}-${rank}-${repeat}"
                out="$work/$label"
                mkdir "$out"
                args=(-p -q 0)
                [[ $mode == name ]] && args+=(-n)
                [[ $format == sam ]] && args+=(-s)
                printf 'RUN %s\n' "$label"
                if ! timeout "$limit" "$launcher" "${mpi_args[@]}" -n "$rank" \
                    "$binary" "$input" "$out" "${args[@]}" > "$work/$label.log" 2>&1; then
                    printf 'FAIL %s; see %s\n' "$label" "$work/$label.log" >&2
                    exit 1
                fi
                if [[ $format == sam ]]; then
                    extension=sam
                else
                    extension=gz
                fi
                files=("$out"/*."$extension")
                ((${#files[@]} > 0)) || { printf 'FAIL %s: no outputs\n' "$label" >&2; exit 1; }
                : > "$work/$label.records"
                for file in "${files[@]}"; do
                    name=${file##*/}
                    stem=${name%.*}
                    decoded="$work/$label.decoded"
                    if [[ $format == sam ]]; then
                        cat -- "$file" > "$decoded"
                    else
                        gzip -cd -- "$file" > "$decoded"
                    fi
                    awk '!/^@/' "$decoded" >> "$work/$label.records"
                    if [[ $mode == coordinate && $stem != unmapped && $stem != discordant ]]; then
                        awk -F '\t' '
                            !/^@/ {
                                strand = int($2 / 16) % 2
                                if (seen && ($4 < pos || ($4 == pos && strand < prev_strand))) exit 1
                                pos = $4; prev_strand = strand; seen = 1
                            }
                        ' "$decoded" || { printf 'FAIL %s: unsorted %s\n' "$label" "$name" >&2; exit 1; }
                    fi
                    if [[ $check_samtools == 1 && $format == sam && -z $baseline &&
                          $stem != unmapped && $stem != discordant ]]; then
                        if [[ $mode == coordinate ]]; then
                            awk -F '\t' -v chr="$stem" '
                                !/^@/ && $3 == chr { print $4, int($2 / 16) % 2 }
                            ' "$work/samtools-coordinate.sam" > "$work/samtools.keys"
                            awk -F '\t' -v chr="$stem" '
                                !/^@/ { if ($3 != chr) exit 1; print $4, int($2 / 16) % 2 }
                            ' "$decoded" > "$work/mpisort.keys" || {
                                printf 'FAIL %s: wrong reference in %s\n' "$label" "$name" >&2; exit 1;
                            }
                        else
                            awk -F '\t' -v chr="$stem" '!/^@/ && $3 == chr { print $1 }' \
                                "$work/samtools-name.sam" > "$work/samtools.keys"
                            awk -F '\t' -v chr="$stem" '
                                !/^@/ { if ($3 != chr) exit 1; print $1 }
                            ' "$decoded" > "$work/mpisort.keys" || {
                                printf 'FAIL %s: wrong reference in %s\n' "$label" "$name" >&2; exit 1;
                            }
                        fi
                        cmp -s "$work/samtools.keys" "$work/mpisort.keys" || {
                            printf 'FAIL %s: sort keys differ from samtools in %s\n' "$label" "$name" >&2; exit 1;
                        }
                    fi
                    if [[ -n $baseline ]]; then
                        if [[ $format == sam ]]; then
                            cmp -s -- "$file" "$baseline/$name"
                        else
                            gzip -cd -- "$baseline/$name" | cmp -s -- "$decoded" -
                        fi || {
                            printf 'FAIL %s: %s differs from baseline\n' "$label" "$name" >&2; exit 1;
                        }
                    fi
                    if [[ -n ${rank_baseline[$rank]:-} ]]; then
                        cmp -s -- "$file" "${rank_baseline[$rank]}/$name" || {
                            printf 'FAIL %s: %s differs from repeat at the same rank count\n' "$label" "$name" >&2; exit 1;
                        }
                    fi
                    if [[ $format == bgzf ]]; then
                        cmp -s -- "$decoded" "${sam_baseline[$mode]}/$stem.sam" || {
                            printf 'FAIL %s: %s differs from SAM output\n' "$label" "$name" >&2; exit 1;
                        }
                    fi
                done
                sort "$work/$label.records" > "$work/$label.sorted"
                cmp -s "$work/expected.records" "$work/$label.sorted" || {
                    printf 'FAIL %s: input and output records differ\n' "$label" >&2; exit 1;
                }
                if [[ -n $baseline ]]; then
                    reference_files=("$baseline"/*."$extension")
                    ((${#files[@]} == ${#reference_files[@]})) || {
                        printf 'FAIL %s: output file count differs\n' "$label" >&2; exit 1;
                    }
                else
                    baseline=$out
                    if [[ $format == sam ]]; then
                        sam_baseline[$mode]=$out
                    fi
                fi
                if [[ -z ${rank_baseline[$rank]:-} ]]; then
                    rank_baseline[$rank]=$out
                fi
                printf 'PASS %s\n' "$label"
            done
        done
    done
done
success=1
printf 'All reproducibility checks passed.\n'
