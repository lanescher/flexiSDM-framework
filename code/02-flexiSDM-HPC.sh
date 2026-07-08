#!/bin/bash

#SBATCH --job-name=02flexiSDM
#SBATCH --array=1-3:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=30000
#SBATCH --hint=nomultithread
#SBATCH --partition=cpu
#SBATCH --account=eesc
#SBATCH --mail-type=ALL
#SBATCH --mail-user=cscher@usgs.gov
#SBATCH -o %x-%A-%a.out
#SBATCH -e %x-%A-%a.err

#mem-per-cpu was 30000

## Load modules (you can see options using 'module avail')
module load cray-R-spatial


## Set the name of the R script to run, and the directory in which to save outputs
script=code/02-flexiSDM.R


# Inputs
num=$1
block=$2

# run your script with inputs
srun Rscript $script $num $block $SLURM_ARRAY_TASK_ID
