#!/bin/bash
# pod226.sh -- doc 226 POD: rigorous arb226 bounds (N0, N1, Ng, NU; 0F m = 0) on the 838-point log grid k = 120*1.01^i
# (i = 0..837, up to 4.97e5), core and exterior, at Omega_lo.  Usage:  P=120 bash pod226.sh [GSJ USJ OM]
# (for s2_k16: GSJ=gs_sup_s2_k16.json USJ=usup209_s2_k16_1_100.json OM=<Omega_lo of s2_k16>)
cd "$(dirname "$0")"; P=${P:-120}; OUT=${OUT:-pod226_out}; mkdir -p $OUT
export OMP_NUM_THREADS=1 NG=${NG:-200} GSJ=${1:-gs_sup_pol_k16.json} USJ=${2:-usup209_pol_k16_1_100.json} OM=${3:-0.4355}
python3 -c "print('\n'.join(f'{120*1.01**i:.6f}' for i in range(838)))" > $OUT/kgrid.txt
job() { k=$1; for lay in core ext; do LAY=$lay python3 arb226.py $k > $OUT/${lay}_$k.txt 2>&1; done; }
export -f job; export OUT
xargs -P $P -I{} bash -c 'job {}' < $OUT/kgrid.txt
for lay in core ext; do LAY=$lay python3 arb226.py inf > $OUT/${lay}_inf.txt 2>&1; done
python3 - <<'PY'
import glob, re, os
OUT = os.environ.get('OUT', 'pod226_out')
def rd(f):
    d = {}
    for l in open(f):
        if l.startswith('k='):
            for key in ('N0', 'N1', 'Ng', 'NU'):
                m = re.search(key + r'<=\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]', l)
                if m: d[key] = float(m.group(1)) + float(m.group(2))
            for key in ('c0', 'cg', 'cU'):
                m = re.search(key + r'=([0-9.e+-]+|nan)', l)
                if m: d[key] = float(m.group(1))
    return d
for lay in ('core', 'ext'):
    inf = rd(f'{OUT}/{lay}_inf.txt'); rows = []
    for f in glob.glob(f'{OUT}/{lay}_[0-9]*.txt'):
        k = float(f.split('_')[-1][:-4]); d = rd(f)
        if d: rows.append((k, d))
    rows.sort()
    bad = [k for k, d in rows if any(v != v for v in d.values())]
    cviol = [k for k, d in rows if d['c0'] > inf['c0'] or d['cg'] > inf['cg']]
    nuinc = [rows[i][0] for i in range(1, len(rows)) if rows[i][1]['NU'] > rows[i-1][1]['NU']]
    print(f"{lay}: {len(rows)} k's; nan: {bad[:5]}; c(k) > c(inf) at: {cviol[:5]}; NU increasing at: {nuinc[:5]}")
    print(f"  max N0 {max(d['N0'] for k, d in rows):.5f}  max Ng {max(d['Ng'] for k, d in rows):.5f}  NU(120) {rows[0][1]['NU']:.5f}"
          f"  max NU {max(d['NU'] for k, d in rows):.5f}  inf: N0 {inf['N0']:.5f} Ng {inf['Ng']:.5f}")
    print("  max_k k^{-1/4} N1 at k = %g" % max(rows, key=lambda kd: kd[0]**-0.25*kd[1]['N1'])[0])
PY
