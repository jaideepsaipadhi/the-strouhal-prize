#!/bin/bash
# 151 queue: large-R1 ladder (osn wake, F=1), resolution & window checks, virtual-origin sensitivity
cd "$(dirname "$0")"
run(){ echo "== $*"; python3 k0L_run.py "$@"; }
run 1000 4000 25 4
run 1000 4000 12.5 2
run 1000 2000 25 4
run 1000 8000 50 4
run 3000 12000 75 7
run 3000 12000 50 4
run 3000 6000 75 7
run 3000 24000 150 7
run 300 1200 3 0.6
run 300 2400 12 1.2
run 300 1200 6 1.2 osn 50
run 300 1200 6 1.2 osn -50
run 1000 4000 25 4 osn 100
