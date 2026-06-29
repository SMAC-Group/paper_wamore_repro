#!/bin/sh
for missing_mechanism in  0.60 0.65 
  do
  for n in  7300 9125 10950
    do
    eval "export missing_mechanism=$missing_mechanism"
    eval "export n=$n"
    sbatch --array=1-5 new_simu_gmwmx_wn_matern_rw_w_missing/launch_new_simu_gmwmx_wn_matern_rw_w_missing.sh
    done
  done
