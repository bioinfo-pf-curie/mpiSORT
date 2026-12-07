# Reproducibility tests

Build mpiSORT first, then run:

```sh
make -C tests
```

The test uses the bundled paired-end SAM file, runs coordinate and name
sorting twice at 1, 2, 4 and 8 MPI ranks, and tests both SAM and BGZF outputs.
It checks byte-for-byte reproducibility at each rank count, SAM bytes and
decompressed BGZF content across rank counts, SAM versus BGZF content, input
record preservation, and mapped coordinate/strand ordering. BGZF compressed
bytes can differ across rank counts even when the decompressed content is
identical. By default, the test also compares the records and per-chromosome
coordinate/strand and read-name sequences with `samtools sort` and
`samtools sort -n`. Record order within an equal sort key is not compared.
The name comparison applies to this bundled input: mpiSORT's name-derived key
is not generally equivalent to samtools' natural read-name ordering.

The full test can take several minutes, especially with one rank. To run a
smaller test or pass options required by your MPI implementation:

```sh
make -C tests RANKS="2 4" REPEATS=2 MPI_ARGS="--oversubscribe"
```

`MPISORT`, `MPIRUN`, `SAMTOOLS`, and `TIMEOUT` customize the executables and
per-run timeout in seconds. Set `CHECK_SAMTOOLS=0` to skip the samtools
comparison. Use `KEEP=1` to retain logs and outputs on success; they are always
retained on failure. The test requires Bash, GNU `timeout`, `awk`, `sort`,
`cmp`, `gzip`, samtools, and an MPI launcher accepting `-n`.

The default test also checks coordinate-sort stability on 12,000 synthetic
single-end records. It verifies that records with the same chromosome,
position, and strand retain their input order at each rank count. It also
checks name-sort stability using repeated names and distinct names that share
a name-derived key, with unique SAM tags identifying the original order.
Run these checks alone with:

```sh
make -C tests stability
```

By default, the stability check uses the `RANKS` values plus 16 ranks; the
reproducibility check's default remains 1, 2, 4, and 8. Set
`STABILITY_RANKS` to choose exactly which ranks the stability check uses, for
example `make -C tests stability STABILITY_RANKS=16`. The stability check also
accepts `MPISORT`, `MPIRUN`, `MPI_ARGS`, `TIMEOUT`, and `KEEP` as described
above.

The default test also checks BGZF output with a short header and paired reads,
including unmapped reads, with and without `-u`. It verifies successful
decompression and record preservation. Run it alone with
`make -C tests bgzf-short-header`; it accepts `RANKS` and the executable,
timeout, and retention options above.

The quality and merge test checks `-q 0` and `-q 30` on single-end and
paired-end inputs, compares merged SAM records with separate outputs, and
checks mapped records' coordinate order. It also checks the current behavior
that fully unmapped records bypass the quality filter. A merged paired-end
file can contain one-mate-unmapped records within a chromosome section, so
this is not a strict whole-file SAM coordinate-order check. Run it alone with
`make -C tests quality-merge`; it accepts `RANKS` and the executable, timeout,
and retention options above.

The paired-end edge-case test covers concordant pairs, interchromosomal
discordant pairs, one or both mates unmapped, and supplementary alignments.
It checks record preservation and output classification in SAM and BGZF,
with and without `-u`. Run it alone with `make -C tests paired-edge-cases`;
it accepts `RANKS` and the executable, timeout, and retention options above.

The single-end test covers mapped reads on two chromosomes and unmapped reads
in coordinate and name modes, with SAM and BGZF output. It checks record
preservation, output classification, and coordinate ordering. Run it alone
with `make -C tests single-end`; it accepts `RANKS` and the executable,
timeout, and retention options above.
