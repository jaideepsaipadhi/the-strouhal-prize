#!/bin/bash
# pod244.sh -- doc 244 POD (CUT=5, Riccati-Q fix arb238q.py): rigorous arb238 bounds (N0, Ng, N1, NU; ALL m >= 1: per-m m <= MMAX + monotone tail) on the
# 838-point log grid k = 120*1.01^i (i = 0..837, to 4.97e5), core + ext, weights D (233) and pol_k16, Omega_lo = 0.4355.
# Each job = one (layout, weights, chunk of CH k's): ~60-70 s main parts + ~5-10 s per k (Bessel prec escalation at some k).
# Usage:  P=120 bash pod244.sh            (s2_k16: add a WS by editing arb238q.py weight table; see doc 238 sec 6)
cd "$(dirname "$0")"; P=${P:-120}; OUT=${OUT:-pod244_out}; CH=${CH:-12}; mkdir -p $OUT
export OMP_NUM_THREADS=1 OUT
python3 -c "print('\n'.join(f'{120*1.01**i:.6f}' for i in range(838)))" > $OUT/kgrid.txt
split -l $CH -d -a 3 $OUT/kgrid.txt $OUT/chunk_
ls $OUT/chunk_* | while read c; do for lay in core ext; do for ws in D pol; do echo "$lay $ws $c"; done; done; done > $OUT/jobs.txt
job() { set -- $1; CUT=5 LAY=$1 WS=$2 MSHOW=1 python3 arb238q.py $(cat $3) > $OUT/${1}_${2}_$(basename $3).txt 2>&1; }
export -f job
xargs -P $P -I{} bash -c 'job "{}"' < $OUT/jobs.txt
python3 - <<'PY'
import glob, re, os
OUT = os.environ.get('OUT', 'pod244_out')
for lay in ('core', 'ext'):
    for ws in ('D', 'pol'):
        rows = {}
        for f in glob.glob(f'{OUT}/{lay}_{ws}_chunk_*.txt'):
            txt = open(f).read()
            if 'Traceback' in txt: print('FAILED', f)
            for l in txt.splitlines():
                if l.startswith('k='):
                    k = float(l.split()[0][2:]); rows[k] = {q: float(v) for q, v in re.findall(r'(N0|Ng|N1|NU)<=([0-9.]+)', l)}
        ks = sorted(rows)
        if not ks: print(lay, ws, 'no data'); continue
        print(f"{lay} {ws}: {len(ks)} k's (of 838)  max N0 {max(rows[k]['N0'] for k in ks):.4f}  max Ng {max(rows[k]['Ng'] for k in ks):.4f}"
              f"  max sqrt(120/k) N1 {max((120/k)**.5*rows[k]['N1'] for k in ks):.4f}  max sqrt(120/k) NU {max((120/k)**.5*rows[k]['NU'] for k in ks):.4f}")
        inc = [k for i, k in enumerate(ks[1:], 1) if (1/k)**.5*rows[k]['NU'] > (1/ks[i-1])**.5*rows[ks[i-1]]['NU']]
        print(f"   k^-1/2 NU increasing at: {inc[:5]} (Lemma 225 hat needs it nonincreasing)")
        with open(f'{OUT}/{lay}_{ws}.txt', 'w') as fo:
            for k in ks: fo.write(f"k={k:g} " + ' '.join(f"{q}<={rows[k][q]:.4f}" for q in ('N0', 'Ng', 'N1', 'NU')) + '\n')
PY
echo "then: cp $OUT/{core,ext}_{D,pol}.txt <scratchpad>/d244/ as {core,ext}_{D,pol}_cut5.txt and run ARB=1 CERT=1 python3 bound244.py D|B K...  (ARB=0/1)"
# m = 0 at CUT=5 (arb244 point values on the same grid; the k-uniform claims come from k244, this is a cross-check), and k244 cover:
for lay in core ext; do (CUT=5 LAY=$lay python3 k244.py 120 > $OUT/k244_$lay.txt 2>&1 &); done
xargs -P $P -I{} bash -c 'set -- {}; CUT=5 LAY=$1 python3 arb244.py $(cat $2) > $OUT/m0_$1_$(basename $2).txt 2>&1' < <(ls $OUT/chunk_* | while read c; do echo core $c; echo ext $c; done)
wait
