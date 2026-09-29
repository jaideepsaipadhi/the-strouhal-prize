export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SPEC_CORE_DIR=/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/rd
cd /root/cyl/prod/final_proof/scripts
while pgrep -f "d2b_bandinv.py 10 16" >/dev/null; do sleep 5; done
(R1=0.044 python3 -u d2b_bandinv.py 10 12 6,8,10 0,2,4 > d2b_logs/n10k12_bandinv_local.log 2>&1; R1=0 python3 -u d2b_bandinv.py 10 12 2,4,6,8,10 -1 > d2b_logs/n10k12_raw_bandinv.log 2>&1) &
(R1=0.044 DEC=0.3 python3 -u d2b_bandinv.py 10 12 2,4,6,8,10 -1 > d2b_logs/n10k12_dec03_bandinv.log 2>&1; R1=0.044 python3 -u d2b_bandinv.py 16 8 2,4,6,8 -1 > d2b_logs/n16k8_bandinv.log 2>&1; R1=0.044 DEC=0.6 python3 -u d2b_bandinv.py 10 12 2,4,6,8,10 -1 > d2b_logs/n10k12_dec06_bandinv.log 2>&1) &
wait
