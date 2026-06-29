#!/bin/bash
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem
#SBATCH --time=00-02:00:00
#SBATCH --mem-per-cpu=45000 # in MB
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --job-name=simu_model_selection_gmwmx_wn_fl_w_missing
#SBATCH --mail-type=NONE
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
module load GCC/13.2.0 R/4.4.1

INFILE=model_selection_wn_fl_rw/simu_model_selection_wn_flicker_rw.R
OUTFILE=model_selection_wn_fl_rw/report/report_${sigma_2_rw}_${SLURM_ARRAY_TASK_ID}.Rout  
OUTLOG=model_selection_wn_fl_rw/outfile/outfile_${sigma_2_rw}_${SLURM_ARRAY_TASK_ID}.out

exec > $OUTLOG 2>&1


srun R CMD BATCH --no-save --no-restore   $INFILE $OUTFILE
                                      