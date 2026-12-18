#!/bin/bash
module load LUMI/23.09
module load systools

SINGULARITY_DIR=$(SINGULARITY_DIR:-.singularity)
SINGULARITY_DIR=$(realpath "$SINGULARITY_DIR")
export SINGULARITY_TMPDIR="/tmp/.singularity"
export SINGULARITY_CACHEDIR="$SINGULARITY_DIR/cache"
mkdir -p $SINGULARITY_TMPDIR $SINGULARITY_CACHEDIR
