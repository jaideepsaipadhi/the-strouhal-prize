export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SPEC_CORE_DIR=/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/rd R1=0.044
cd /root/cyl/prod/final_proof/scripts
python3 -u d2b_bandinv.py 10 16 2,4,6,8,10,12,14,16 -1 > d2b_logs/n10k16_bandinv.log 2>&1 &
python3 -u d2b_l2.py 10 16 > d2b_logs/n10k16_l2.log 2>&1
wait
