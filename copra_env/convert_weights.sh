#!/bin/bash
singularity exec --bind "$PWD:$PWD" copra_lumi_external_weights.sif python3 "$PWD/convert_copra_and_rinalmo_weights.py" ./weights_original ./weights
