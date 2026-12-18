#!/bin/bash
module reset
module load CrayEnv
module load cotainr
cotainr build biopython_container.sif --system=lumi-g --conda-env=biopython_env/env.yml
