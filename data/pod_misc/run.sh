cd /workspace/cyl/prod/final_proof/scripts/a378
G=8:2.1:20:2.9:30:3.6:40:4.1:50:4.5:62:5:100:6:200:8.5
unset GAL_GRADE
export JAC_SUBCHUNK=48 GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN OMP_NUM_THREADS=27 OPENBLAS_NUM_THREADS=27 MKL_NUM_THREADS=27
L=/workspace/prod_red.log
for attempt in 1 2; do
  [ $attempt = 2 ] && export RESUME=1 && cp $L /workspace/prod_red.crash1.log
  python3 -u -c "
import faulthandler, sys, runpy
faulthandler.dump_traceback_later(1800, repeat=True, file=sys.stderr)
sys.argv = ['prod_red.py','/workspace/R300_orbit_23_14_128_8.npz','23,14,128,8','8,14,1600,18,L0,G$G,Z~62:256','62','256','70','0.7','/workspace/R300_red.npz']
runpy.run_path('prod_red.py', run_name='__main__')" > $L 2>&1
  grep -q "CONVERGED\|LINE SEARCH FAILED\|ABORT" $L && break
done
echo "run.sh finished (attempt $attempt)" >> $L
