#!/bin/bash
#SBATCH --job-name=recombine
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --mail-type=NONE
#SBATCH --output simu_wn_matern_rw_w_missing_w_mdl_selection/outfile/outfile_recombine.out
module load GCC/13.2.0 R/4.4.1
INFILE=simu_wn_matern_rw_w_missing_w_mdl_selection/recombine.R
OUTFILE=simu_wn_matern_rw_w_missing_w_mdl_selection/report/recombine.Rout
srun R CMD BATCH $INFILE $OUTFILE
