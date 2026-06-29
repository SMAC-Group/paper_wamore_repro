#!/bin/bash
#SBATCH --job-name=recombine_my_simu
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:15:00
#SBATCH --partition=debug-cpu,shared-cpu,shared-bigmem,public-cpu,public-bigmem
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --mail-type=NONE
#SBATCH --output model_selection_wn_fl_rw/outfile/outfile_recombine.out
module load GCC/9.3.0 OpenMPI/4.0.3 R/4.0.0
INFILE=model_selection_wn_fl_rw/recombine.R
OUTFILE=model_selection_wn_fl_rw/report/recombine.Rout
srun R CMD BATCH $INFILE $OUTFILE
