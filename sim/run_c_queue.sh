#!/bin/bash
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
printf "%s\n" "V1 0-9" "V2 0-9" "V2b 0-9" "V2E 0-9" "C1 W1 0-9" "C1 W2 0-9" | \
  xargs -P2 -L1 bash -c 'python3 tc_run_c.py $0 $1 $2 > logs_c/${0}_${1}_${2}.log 2>&1'
echo done > logs_c/ALLDONE
