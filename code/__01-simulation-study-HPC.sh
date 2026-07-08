#!/bin/bash

#SBATCH --job-name=simStudy
#SBATCH --array=1-20:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=3
#SBATCH --mem-per-cpu=30000
#SBATCH --hint=nomultithread
#SBATCH --time=00-6:00:00
#SBATCH --partition=cpu
#SBATCH --account=eesc
#SBATCH --mail-type=ARRAY_TASKS,FAIL,END
#SBATCH --mail-user=cscher@usgs.gov
#SBATCH -o %x-%A-%a.out
#SBATCH -e %x-%A-%a.err

## Load modules (you can see options using 'module avail')
module load cray-R-spatial


## Set the name of the R script to run
script=/caldera/hovenweep/projects/usgs/ecosystems/eesc/cscher/iSDM-framework/code/simulation-study.R


# species index is the array task ID (1-20)
# 1-10: non-spatial; 11-20: spatial (set inside the R script)

# run R script with species index as the only argument
srun --cpu-bind=none Rscript $script $SLURM_ARRAY_TASK_ID
