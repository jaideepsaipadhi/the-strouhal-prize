for i in 1 2 3 4 5 6; do IW=$i NL=12 ORTHO=0 CELL=0.816 WEMG=6.57 WQ=0.153 BETA=0.1 S=0.132 SGK=0.229 WSMOOTH=0 python -u hlanc.py 2>&1 | grep "step\|Error\|Killed" >> /tmp/hl.log; done
