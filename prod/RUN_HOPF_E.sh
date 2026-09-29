#!/bin/bash
# THE DECISIVE TEST of the harmonic-DtN diagnosis, at FIXED R_n = 20 and M = 56. No domain enlargement.
#
#   ./RUN_HOPF_E.sh            (uses the saved M=56 ladder steps)
#
# Step 0 is the omdtn_e regression: lam_e = 0 must reproduce the steady operator to machine precision.
# If that fails, STOP -- the complex rewrite changed the steady problem and every existing result moves.
#
# Then one self-consistent Stage B solve per Re on the saved ladder. What decides it:
#   * sigma must move DOWN substantially (Re_c moves UP toward the physical ~46.7)
#   * St must move only slightly, and stay in 0.10-0.16
#   * if sigma barely moves, the mechanism is wrong -- say so and go back to the domain hypothesis
set -u
cd "$(dirname "$0")"
export WMAP=${WMAP:-0.35} LAMTOL=${LAMTOL:-1e-8} LAMIT=${LAMIT:-20}

echo "=== regression: lam_e = 0 must reproduce the steady DtN ==="
python3 omdtn_e.py || { echo "REGRESSION FAILED -- stopping"; exit 1; }

echo
for ST in steadyO_20_6_12_56_Re46.npz steadyO_20_6_12_56_Re48.npz steadyO_20_6_12_56_Re50.npz; do
  [ -f "$ST" ] || { echo "skip $ST (not present)"; continue; }
  echo "=== $ST ==="
  python3 run_hopf_e.py "$ST" 0.02 0.40 8 || echo "  FAILED on $ST"
  echo
done

echo "=== summary ==="
python3 - <<'PY'
import glob, numpy as np
rows = []
for fn in sorted(glob.glob('hopfE_*.npz')):
    z = np.load(fn)
    rows.append((float(z['Re']), complex(z['lam_e_steady']), complex(z['lam_e'])))
if not rows:
    print('  no hopfE_*.npz produced'); raise SystemExit
print('   Re     sigma(steady)  sigma(harmonic)    dsigma      St(steady)  St(harmonic)')
for Re, a, b in sorted(rows):
    print('  %5.1f   %+11.6f   %+13.6f   %+10.6f   %9.4f   %11.4f'
          % (Re, a.real, b.real, b.real-a.real, a.imag/np.pi, b.imag/np.pi))
s = sorted(rows)
if len(s) >= 2:
    x = [r[0] for r in s]; y = [r[2].real for r in s]
    if y[0]*y[-1] < 0:
        i = next(j for j in range(1, len(y)) if y[j-1]*y[j] < 0)
        Rc = x[i-1] + (x[i]-x[i-1])*(-y[i-1])/(y[i]-y[i-1])
        print('  -> harmonic-DtN Re_c bracketed in this window at %.3f  (physical ~46.7)' % Rc)
    else:
        print('  -> no sign change in this window; growth is %s throughout, extend the ladder'
              % ('positive' if y[0] > 0 else 'negative'))
PY
