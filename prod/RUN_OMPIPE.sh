#!/bin/bash
# THE om-ANNULUS PIPELINE. Validated operator (MMS order 2.00-2.02, mmsom.py) -> steady -> Hopf.
#   cd /root/cyl/prod && nohup ./RUN_OMPIPE.sh > ompipe.log 2>&1 &
#   tail -f ompipe.log
set -u; cd "$(dirname "$0")"
echo "=== gate: MMS must be order 2 before anything downstream ==="
python3 mmsom.py || exit 1
echo; echo "=== far-field truncation + Hopf ==="
python3 hopfom.py
