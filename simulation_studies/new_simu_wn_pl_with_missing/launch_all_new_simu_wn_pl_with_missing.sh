#!/bin/sh
for missing_mechanism in  1 0.95 0.90 0.85 0.80 0.75 0.70 0.65 0.60 
  do
  for n in  10950  
    do
    eval "export missing_mechanism=$missing_mechanism"
    eval "export n=$n"
    sbatch --array=1-1000 new_simu_gmwmx_wn_pl_w_missing/launch_new_simu_gmwmx_wn_pl_w_missing.sh
    done
  done
