#!/bin/bash

#singularity exec --bind "$PWD" copra_lumi_external_weights.sif python3 "convert_rinalmo_weights.py" weights/rinalmo_giga_pretrained.pt weights/rinalmo_giga_pretrained_non_flash.pt
singularity exec --bind "$PWD:$PWD" copra_lumi_external_weights.sif python3 "$PWD/convert_copra_and_rinalmo_weights.py" ./weights_original ./weights
