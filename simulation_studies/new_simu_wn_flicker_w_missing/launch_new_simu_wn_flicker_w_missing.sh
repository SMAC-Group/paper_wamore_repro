#!/bin/bash
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem,public-longrun-cpu
#SBATCH --time=00-01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=25000 # in MB
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --job-name=simu_gmwmx_wn_flicker_w_missing
#SBATCH --mail-type=NONE
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

module load GCC/13.2.0 R/4.4.1

INFILE=new_simu_gmwmx_wn_fl_w_missing/new_simu_wn_flicker_w_missing.R
OUTFILE=new_simu_gmwmx_wn_fl_w_missing/report/report_${missing_mechanism}_${n}_${SLURM_ARRAY_TASK_ID}.Rout  
OUTLOG=new_simu_gmwmx_wn_fl_w_missing/outfile/outfile_${missing_mechanism}_${n}_${SLURM_ARRAY_TASK_ID}.out

exec > $OUTLOG 2>&1

srun R CMD BATCH --no-save --no-restore $INFILE $OUTFILE
                                      
