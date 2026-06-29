#!/bin/bash
#SBATCH --job-name=recombine
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem
#SBATCH --mail-user=your_email
#SBATCH --mail-type=NONE
#SBATCH --output new_simu_gmwmx_wn_matern_rw_w_missing/outfile/outfile_recombine.out
module load GCC/13.2.0 R/4.4.1
INFILE=new_simu_gmwmx_wn_matern_rw_w_missing/recombine.R
OUTFILE=new_simu_gmwmx_wn_matern_rw_w_missing/report/recombine.Rout
srun R CMD BATCH $INFILE $OUTFILE