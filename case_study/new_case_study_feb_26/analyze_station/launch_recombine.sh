#!/bin/bash
#SBATCH --job-name=recombine
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --mail-type=NONE
#SBATCH --output new_case_study_feb_26/outfile/outfile_recombine.out
module load GCC/13.2.0 R/4.4.1
INFILE=new_case_study_feb_26/recombine.R
OUTFILE=new_case_study_feb_26/report/recombine.Rout
srun R CMD BATCH $INFILE $OUTFILE
