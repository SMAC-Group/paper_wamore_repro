#!/bin/bash
#SBATCH --partition=shared-cpu,shared-bigmem,public-cpu,public-bigmem,public-longrun-cpu
#SBATCH --time=00-02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=40000 # in MB
#SBATCH --mail-user=lionel.voirol@unige.ch
#SBATCH --job-name=analyze_station
#SBATCH --mail-type=NONE
module load GCC/13.2.0 R/4.4.1

INFILE=new_case_study_feb_26/analyze_station.R
OUTFILE=new_case_study_feb_26/report/report_${SLURM_ARRAY_TASK_ID}.Rout  
OUTLOG=new_case_study_feb_26/outfile/outfile_${SLURM_ARRAY_TASK_ID}.out

exec > $OUTLOG 2>&1

srun R CMD BATCH --no-save --no-restore $INFILE $OUTFILE
                                      
