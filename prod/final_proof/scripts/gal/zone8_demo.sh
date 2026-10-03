#!/bin/bash
# zone8_demo.sh -- v94: self-contained, auto-reported demonstration of ZONE_SPEC sec.11 #8 (outer-zone band-edge drop) on a
# small LOCAL case, with all three orbits on ONE Omega branch (like-for-like; replaces the old s12/s24/z comparison).
#
#   bash zone8_demo.sh                      # defaults: R=100, 8,6,24,2, Z~10.04 M_in=12 M_out=24, seed /tmp/claude-0/sd/r100.npz
#   W=/tmp/x SEED=... R=100 SIZE=8,6,24,2 MIN=12 RD=~10.04 bash zone8_demo.sh
#
# Chain (every orbit is continued from the previous one, so they share the branch):
#   sMout : Newton  SEED          -> single zone  E,p,M_out,K
#   z     : Newton  sMout         -> two-zone     E,p,M_out,K + GAL_ZONE=RD,MIN,M_out
#   sMin  : Newton  trunc(z)      -> single zone  E,p,M_in,K      (zone8_proxy truncation as the seed)
#   sMoutB: Newton  embed(z)      -> single zone  E,p,M_out,K     (branch check: |Om(sMoutB)-Om(sMout)| <= 1e-8)
# then def350 --edge on z / sMin / sMout and a350/zone8_def350.py (gated: (A) consistency, (B) gain >= 10x on the outer
# elements that M_out resolves).  Prints a one-line DEMO verdict; exit 0 = PASS.  Cost: ~2-4 min on 2 cores, < 1 GB.
set -u
cd "$(dirname "$0")"; G=$PWD; SC=$(cd .. && pwd); D=$SC/a350
W=${W:-/tmp/claude-0/zone8_demo}; SEED=${SEED:-/tmp/claude-0/sd/r100.npz}; R=${R:-100}
SIZE=${SIZE:-8,6,24,2}; MIN=${MIN:-12}; RD=${RD:-~10.04}; TOL=${TOL:-1e-10}; RES=${RES:-0.1}; GAIN=${GAIN:-10}
IFS=, read -r E P MOUT K REST <<< "$SIZE"; SMIN=$E,$P,$MIN,$K${REST:+,$REST}
ZONE="$RD,$MIN,$MOUT"
mkdir -p $W; cd $W
export GAL_R=$R OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} PYTHONPATH=$G:$SC; unset GAL_ZONE
nt() { echo "[zone8_demo] $*"; }
newton() { # seed size out [zone]
  GAL_ZONE=${4:-} python3 $G/gal_newton.py --seed $1 --size $2 --out $3 --tol $TOL --threads 1 > ${3%.npz}.log 2>&1 \
    || { nt "FAIL: Newton $1 -> $2 (see $W/${3%.npz}.log)"; exit 2; }
}
om() { python3 -c "import numpy as np;z=np.load('$1');print(repr(float(z['x'][-1])))"; }
[ -f "$SEED" ] || { nt "FAIL: seed $SEED missing"; exit 2; }
nt "R=$R  size $SIZE  zone $ZONE  seed $SEED  W=$W"
newton $SEED $SIZE sMout.npz
newton sMout.npz $SIZE z.npz "$ZONE"
python3 $D/zone8_proxy.py z.npz trunc.npz > /dev/null || { nt "FAIL: truncation"; exit 2; }
newton trunc.npz $SMIN sMin.npz
python3 - <<EOF || { nt "FAIL: embed"; exit 2; }
import json, numpy as np, gal_core as gc, gal_newton as gn
z = np.load('z.npz', allow_pickle=True); meta = json.loads(str(z['meta']))
ss = gc.size_str(meta.get('size_spec') or meta['size']['spec']); ds = gc.size_str(','.join(t for t in ss.split(',') if not t.startswith('Z')))
meta['size'] = gc.size_meta(ds); meta['size_spec'] = ds
np.savez('embed.npz', x=gn.prolong_gal(z['x'], ss, ds), meta=json.dumps(meta))
EOF
newton embed.npz $SIZE sMoutB.npz
OA=$(om sMout.npz); OB=$(om sMoutB.npz); OZ=$(om z.npz); OI=$(om sMin.npz)
BR=$(python3 -c "print('PASS' if abs($OA-$OB)<=1e-8 else 'FAIL')")
nt "Omega: sMout $OA | sMoutB(from z) $OB -> same branch $BR | z $OZ | sMin $OI"
for f in z sMin sMout; do zt=; [ $f = z ] && zt=$ZONE
  ( cd $D && GAL_ZONE=$zt python3 def350.py $W/$f.npz --edge --json=$W/$f.json > $W/d_$f.log 2>&1 ) || { nt "FAIL: def350 $f"; exit 2; }
done
python3 $D/zone8_def350.py z.json sMin.json sMout.json --res=$RES --gain=$GAIN > zone8.txt 2>&1; ZRC=$?
cat zone8.txt
python3 - <<EOF
import json
z, s = json.load(open('z.json')), json.load(open('sMin.json'))
Mi = z['zone']['M_in']; oz = [e for e in z['per_element'] if e['M_e'] != Mi]; os_ = [s['per_element'][e['e']] for e in oz]
print('[zone8_demo] outer band-edge (|m| in (M_e, 2M_e]) per element  zone -> single M_in  gain:')
for a, b in zip(oz, os_): print('   e%-2d [%6.1f,%6.1f]  %.3e  %.3e  %6.1fx' % (a['e'], a['ra'], a['rb'], a['B_edge'], b['B_edge'], b['B_edge'] / max(a['B_edge'], 1e-300)))
EOF
V=$([ $ZRC = 0 ] && [ $BR = PASS ] && echo PASS || echo FAIL)
nt "DEMO $V  (zone8 rc=$ZRC, branch $BR)  logs: $W"
[ $V = PASS ]
