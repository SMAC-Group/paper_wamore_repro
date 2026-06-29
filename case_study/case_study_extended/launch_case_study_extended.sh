#!/bin/bash
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem,public-longrun-cpu
#SBATCH --time=00-18:00:00
#SBATCH --mem-per-cpu=30000 # in MB
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --job-name=case_study_extended
#SBATCH --mail-type=NONE
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
module load GCC/9.3.0 OpenMPI/4.0.3 R/4.0.0

INFILE=extended_case_study/case_study_extended.R
OUTFILE=extended_case_study/report/report_${SLURM_ARRAY_TASK_ID}.Rout
OUTLOG=extended_case_study/outfile/outfile_${SLURM_ARRAY_TASK_ID}.out

exec > $OUTLOG 2>&1


srun R CMD BATCH $INFILE $OUTFILE

