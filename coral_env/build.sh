#!/bin/bash
source lumi-container-build-env.sh
singularity build coral_lumi.sif coral_env/coral_lumi.def
