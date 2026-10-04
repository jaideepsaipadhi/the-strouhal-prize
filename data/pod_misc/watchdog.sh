while kill -0 1764 2>/dev/null; do sleep 60; done
L=/workspace/prod_red.log
if grep -q "CONVERGED\|LINE SEARCH FAILED\|ABORT" $L; then echo "watchdog: clean exit, no relaunch" >> $L; exit; fi
cp $L /workspace/prod_red.crash1.log
cd /workspace/cyl/prod/final_proof/scripts/a378
G=8:2.1:20:2.9:30:3.6:40:4.1:50:4.5:62:5:100:6:200:8.5
RESUME=1 GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_GRADE=${G//:/,} OMP_NUM_THREADS=27 OPENBLAS_NUM_THREADS=27 MKL_NUM_THREADS=27 \
  python3 -u prod_red.py /workspace/R300_orbit_23_14_128_8.npz 23,14,128,8 8,14,1280,18,L0,G$G,Z~62:256 62 256 70 0.7 /workspace/R300_red.npz > $L 2>&1
