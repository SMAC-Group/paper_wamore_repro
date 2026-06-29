#!/bin/sh
#  for sigma_2_rw in in $(seq 0 0.1 1)
# seq(0.00, .04, length.out = 11) for 20 years of daily data
# seq(0.00, .02, length.out = 11) for 40 years of daily data
# for sigma_2_rw in $(seq 0 0.002 0.034)
# for sigma_2_rw in $(seq 0.036 0.002 .07)
for sigma_2_rw in $(seq 0.16 0.01 0.34)
  do
    eval "export sigma_2_rw=$sigma_2_rw"
    sbatch --array=1-500 model_selection_wn_fl_rw/launch_simu_model_selection_wn_fl_rw.sh
    done
