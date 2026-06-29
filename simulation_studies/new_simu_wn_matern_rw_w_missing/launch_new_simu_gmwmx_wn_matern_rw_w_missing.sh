#!/bin/bash
#SBATCH --partition=public-longrun-cpu,public-bigmem,public-cpu
#SBATCH --time=02-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=55000 # in MB
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --job-name=simu_gmwmx_wn_matern_rw_w_missing
#SBATCH --mail-type=NONE
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

module load GCC/13.2.0 R/4.4.1

INFILE=new_simu_gmwmx_wn_matern_rw_w_missing/simu_gmwmx_wn_matern_rw_w_missing.R
OUTFILE=new_simu_gmwmx_wn_matern_rw_w_missing/report/report_${missing_mechanism}_${SLURM_ARRAY_TASK_ID}_${n}.Rout  
OUTLOG=new_simu_gmwmx_wn_matern_rw_w_missing/outfile/outfile_${missing_mechanism}_${SLURM_ARRAY_TASK_ID}_${n}.out

exec > $OUTLOG 2>&1

srun R CMD BATCH --no-save --no-restore $INFILE $OUTFILE
                                      
