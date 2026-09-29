#!/bin/bash
# FINISH-ORBIT (32_POD_DERISK.md sec 1).  Run on the pod AFTER newton_ff2.py has exited:
#   bash finish_orbit.sh [WORKDIR=/workspace/orbit65v5] [ORBIT=orbit65v5_FF2_N72_K8.npy] [N=72] [K=8] [PC=harm2]
# 1. refuses to run while newton_ff2.py is alive (it has spec_core imported; patching under it is harmless but its
#    output would come from the UNPATCHED model)
# 2. backs up spec_core.py -> spec_core.py.pre_dealias (once) and applies spec_core_dealias.patch (idempotent)
# 3. copies spec_pc2.py / finish_orbit.py / decay.py / symmetrise.py next to spec_core.py
# 4. finish_orbit.py: |R| and ||x-Sx|| raw -> Fix(S) projection (saves *_FIXS.npy) -> Newton polish with 'harm2'
#    (saves *_POL.npy + *_POL_phiref.npy) -> reports |R|, ||x-Sx||, St, drag
# 5. decay.py on the polished orbit (harmonic / angular decay, K and Np estimates)
# Revert the patch: cp spec_core.py.pre_dealias spec_core.py
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="${1:-/workspace/orbit65v5}"; ORB="${2:-orbit65v5_FF2_N72_K8.npy}"; N="${3:-72}"; K="${4:-8}"; PC="${5:-harm2}"
cd "$W"
if pgrep -f "newton_ff2.py" >/dev/null 2>&1; then echo "newton_ff2.py still running -- wait for it to exit"; exit 2; fi
[ -f "$ORB" ] || { echo "no $ORB in $W"; exit 2; }
for f in spec_pc2.py finish_orbit.py decay.py symmetrise.py spec_core_dealias.patch; do
  [ "$HERE/$f" -ef "$W/$f" ] || cp "$HERE/$f" "$W/"
done
if grep -q "DEALIASED (28_DEALIAS_PATCH" spec_core.py; then
  echo "spec_core.py already dealias-patched"
else
  [ -f spec_core.py.pre_dealias ] || cp spec_core.py spec_core.py.pre_dealias
  patch -p0 --dry-run < spec_core_dealias.patch && patch -p0 < spec_core_dealias.patch
  grep -q "DEALIASED (28_DEALIAS_PATCH" spec_core.py && echo "patch applied (backup spec_core.py.pre_dealias)"
fi
rm -rf __pycache__
BASE="${ORB%.npy}"
export PC_WORKERS="${PC_WORKERS:-9}"          # parallel build of the time-mean blocks inside harm2
python3 -u finish_orbit.py "$ORB" "$N" "$K" "$PC" 6 "${BASE}_POL.npy" 2>&1 | tee "${BASE}_POL.log"
python3 -u decay.py "${BASE}_POL.npy" "$N" "$K" 2>&1 | tee "${BASE}_POL_decay.log"
