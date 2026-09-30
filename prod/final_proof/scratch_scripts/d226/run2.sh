cd /root/cyl/prod/final_proof/scripts
export OMP_NUM_THREADS=1 NG=200
python3 arb226.py 7680 1500 > /tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/d226/core_fix.txt 2>&1
LAY=ext python3 arb226.py 7680 1500 > /tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/d226/ext_fix.txt 2>&1
OM=0.4365431628 python3 arb226.py 120 > /tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/d226/core_om.txt 2>&1
