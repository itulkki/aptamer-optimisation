#!/bin/bash -l
#SBATCH --job-name=aptamer
#SBATCH --output=aptamer-%j.out
#SBATCH --partition=standard-g
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=2-00:00:00
#SBATCH --account=project_<number>

# these are required e.g. in dev-g partiton, but not in standard-g
#SBATCH --gpus-per-node=8
#SBATCH --cpus-per-task=56
#SBATCH --mem=0 #get all memory on the node

srun python3 src/main.py
