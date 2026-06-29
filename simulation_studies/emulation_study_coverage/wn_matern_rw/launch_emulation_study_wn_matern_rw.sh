#!/bin/bash
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem,public-longrun-cpu
#SBATCH --account=victoria
#SBATCH --time=00-06:00:00
#SBATCH --mem-per-cpu=30000 # in MB
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --job-name=emulation_study
#SBATCH --mail-type=NONE
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
module load GCC/9.3.0 OpenMPI/4.0.3 R/4.0.0

INFILE=emulation_study_wn_matern_rw_coverage/emulation_study_coverage_wn_matern_rw.R
OUTFILE=emulation_study_wn_matern_rw_coverage/report/report_${SLURM_ARRAY_TASK_ID}.Rout
OUTLOG=emulation_study_wn_matern_rw_coverage/outfile/outfile_${SLURM_ARRAY_TASK_ID}.out

exec > $OUTLOG 2>&1


srun R CMD BATCH $INFILE $OUTFILE

