#!/bin/bash
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem,public-longrun-cpu
#SBATCH --account=victoria
#SBATCH --time=00-12:00:00
#SBATCH --mem-per-cpu=45000 # in MB
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --job-name=simu_wn_matern_rw_w_missing_w_mdl_selection
#SBATCH --mail-type=NONE
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
module load GCC/13.2.0 R/4.4.1

INFILE=simu_wn_matern_rw_w_missing_w_mdl_selection/simu_wn_matern_rw_w_missing_w_mdl_selection.R
OUTFILE=simu_wn_matern_rw_w_missing_w_mdl_selection/report/report_${SLURM_ARRAY_TASK_ID}.Rout
OUTLOG=simu_wn_matern_rw_w_missing_w_mdl_selection/outfile/outfile_${SLURM_ARRAY_TASK_ID}.out

exec > $OUTLOG 2>&1


srun R CMD BATCH --no-save --no-restore  $INFILE $OUTFILE

