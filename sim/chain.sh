#!/bin/bash
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while [ ! -f logs_c/ALLDONE ]; do sleep 20; done

printf "%s\n" "diag_b1_hmc_crossfit.py" "diag_b2_b3.py B3" "diag_b2_b3.py B2" "g1_gjr_fhs.py 0,1,2,3,4 a" "g1_gjr_fhs.py 5,6,7,8,9 b" \
 "g2_p_uncertainty.py 0 oracle,y10" "g2_p_uncertainty.py 1 oracle,y10" "g2_p_uncertainty.py 0 y30" "g2_p_uncertainty.py 2 oracle,y10" "g2_p_uncertainty.py 1 y30" \
 "g2_p_uncertainty.py 3 oracle,y10" "g2_p_uncertainty.py 2 y30" "g2_p_uncertainty.py 4 oracle,y10" "g2_p_uncertainty.py 3 y30" "g2_p_uncertainty.py 4 y30" | \
 xargs -P2 -I{} bash -c 'n=$(echo "{}" | tr " ,." "___"); python3 {} > logs_x/$n.log 2>&1; 
echo done > logs_x/ALLDONE
