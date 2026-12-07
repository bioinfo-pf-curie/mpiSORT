ROOT := $(abspath ..)
MPISORT ?= $(ROOT)/src/mpiSORT
MPIRUN ?= mpirun
MPI_ARGS ?=
SAMTOOLS ?= samtools
CHECK_SAMTOOLS ?= 1
RANKS ?= 1 2 4 8
STABILITY_RANKS ?= $(RANKS) $(if $(filter 16,$(RANKS)),,16)
REPEATS ?= 2
TIMEOUT ?= 300
KEEP ?= 0

.PHONY: test reproducibility stability bgzf-short-header paired-edge-cases single-end quality-merge

test: reproducibility stability bgzf-short-header paired-edge-cases single-end quality-merge

reproducibility:
	@MPISORT="$(MPISORT)" MPIRUN="$(MPIRUN)" MPI_ARGS="$(MPI_ARGS)" \
	  RANKS="$(RANKS)" REPEATS="$(REPEATS)" TIMEOUT="$(TIMEOUT)" \
	  KEEP="$(KEEP)" SAMTOOLS="$(SAMTOOLS)" CHECK_SAMTOOLS="$(CHECK_SAMTOOLS)" \
	  bash "$(ROOT)/tests/reproducibility.sh"

stability:
	@MPISORT="$(MPISORT)" MPIRUN="$(MPIRUN)" MPI_ARGS="$(MPI_ARGS)" \
	  RANKS="$(STABILITY_RANKS)" TIMEOUT="$(TIMEOUT)" KEEP="$(KEEP)" \
	  bash "$(ROOT)/tests/stability.sh"

bgzf-short-header:
	@MPISORT="$(MPISORT)" MPIRUN="$(MPIRUN)" MPI_ARGS="$(MPI_ARGS)" \
	  RANKS="$(RANKS)" TIMEOUT="$(TIMEOUT)" KEEP="$(KEEP)" \
	  bash "$(ROOT)/tests/bgzf-short-header.sh"

paired-edge-cases:
	@MPISORT="$(MPISORT)" MPIRUN="$(MPIRUN)" MPI_ARGS="$(MPI_ARGS)" \
	  RANKS="$(RANKS)" TIMEOUT="$(TIMEOUT)" KEEP="$(KEEP)" \
	  bash "$(ROOT)/tests/paired-edge-cases.sh"

single-end:
	@MPISORT="$(MPISORT)" MPIRUN="$(MPIRUN)" MPI_ARGS="$(MPI_ARGS)" \
	  RANKS="$(RANKS)" TIMEOUT="$(TIMEOUT)" KEEP="$(KEEP)" \
	  bash "$(ROOT)/tests/single-end.sh"

quality-merge:
	@MPISORT="$(MPISORT)" MPIRUN="$(MPIRUN)" MPI_ARGS="$(MPI_ARGS)" \
	  RANKS="$(RANKS)" TIMEOUT="$(TIMEOUT)" KEEP="$(KEEP)" \
	  bash "$(ROOT)/tests/quality-merge.sh"
