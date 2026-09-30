cd /root/cyl/prod/final_proof/scripts
export OMP_NUM_THREADS=1 NG=200
python3 arb226.py 120 140 160 240 960 1500 7680 30720 122880 497000 inf > /tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/d226/core_v2.txt 2>&1
LAY=ext python3 arb226.py 120 140 160 240 960 1500 7680 30720 122880 497000 inf > /tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/d226/ext_v2.txt 2>&1
