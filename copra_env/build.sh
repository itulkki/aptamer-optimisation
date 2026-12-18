#!/bin/bash
source lumi-container-build-env.sh
cd copra_env
singularity build copra_lumi_external_weights.sif copra_lumi_external_weights.def
./download_weights.sh
mv weigths original_weights
./convert_weights.sh
mv copra_lumi_external_weights.sif ..
