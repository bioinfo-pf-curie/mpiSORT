ROOT := $(abspath ..)
MPISORT ?= $(ROOT)/src/mpiSORT
MPIRUN ?= mpirun
MPI_ARGS ?=
SAMTOOLS ?= samtools
CHECK_SAMTOOLS ?= 1
RANKS ?= 1 2 4 8
REPEATS ?= 2
TIMEOUT ?= 300
KEEP ?= 0

.PHONY: test reproducibility

test: reproducibility

reproducibility:
	@MPISORT="$(MPISORT)" MPIRUN="$(MPIRUN)" MPI_ARGS="$(MPI_ARGS)" \
	  RANKS="$(RANKS)" REPEATS="$(REPEATS)" TIMEOUT="$(TIMEOUT)" \
	  KEEP="$(KEEP)" SAMTOOLS="$(SAMTOOLS)" CHECK_SAMTOOLS="$(CHECK_SAMTOOLS)" \
	  bash "$(ROOT)/tests/reproducibility.sh"
