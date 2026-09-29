"""px_summary.py -- assemble 106 tables from px_fft_*.json and px_sym.json (float, IND).
k in {1,2,4}: localized FFT values (a),(b),(c).  k in {16,64}: whole-plane symbol majorants
  (a),(b) <= sup|d1chi - nu Lap chi| r_k + 2 nu sup|grad chi| g_k + pressure part (k-independent, FFT)
  (c)     <= sup_{r>=R1}|Ub-e1| g_k + sup_{r>=R1}|grad Ub| r_k
Oscillating harmonics (model, ASSUMED): |U_j| <= A q^{j-1} sqrt(10/R1), |grad U_j| <= |U_j|(0.51 j + 1/sqrt(4 nu R1)),
  A = 0.4, q = 0.3, j = 1..3;  row k: sum_{j, sign, k-+j != 0} |U_j| g_{k-+j} + |grad U_j| r_{k-+j}; k-+j = 0 -> inf in L2.
"""
import json, glob, math, sys
sys.path.insert(0, '.')
import numpy as np
from px_core import symbol_norms, NU, FD, Grid, wake
fft = {}
for f in glob.glob('px_fft_*.json'): fft.update(json.load(open(f)))
sym = json.load(open('px_sym.json'))
SN = {}
def sn(k):
    k = abs(k)
    if k == 0: return (math.inf, math.inf)
    if k not in SN: SN[k] = symbol_norms(k)
    return SN[k]
g = Grid(512, 1024); w1, w2, g11, g12, g21, g22 = wake(g)
wm = np.hypot(w1, w2); gm = np.sqrt(g11**2 + g12**2 + g21**2 + g22**2)
def wsup(R): m = g.r >= R; return float(wm[m].max()), float(gm[m].max())
A, q = 0.4, 0.3
def osc(k, R1):
    tot = 0.0
    for j in (1, 2, 3):
        U = A*q**(j-1)*math.sqrt(10/R1); G = U*(0.51*j + 1/math.sqrt(4*NU*R1))
        for s in (1, -1):
            r_, g_ = sn(k - s*j); tot += U*g_ + G*r_
    return tot
rows = []; R1s = [10, 20, 30, 50]; R2s = [50, 100, 200]
print("R1 R2 prof k | a b c osc | total(no osc) total")
for R1 in R1s:
    ws, gs = wsup(R1)
    for R2 in R2s:
        if R2 <= R1: continue
        for prof in ('lin', 'log'):
            for k in (1, 2, 4, 16, 64):
                key = lambda op, kk: fft.get(f"{R1}|{R2}|{prof}|{op}|{kk}", [None])[0]
                if k <= 4:
                    a, b, c = key('a', k), key('b', k), key('c', k); src = 'fft'
                else:
                    r_, g_ = sn(k); ca = sym[f"cut|{R1}|{R2}|{prof}|a"]; cb = sym[f"cut|{R1}|{R2}|{prof}|b"]
                    pa, pb = key('pa', 0), key('pb', 0)
                    a = ca[0]*r_ + 2*NU*ca[1]*g_ + (pa or math.nan)
                    b = cb[0]*r_ + 2*NU*cb[1]*g_ + (pb or math.nan)
                    c = ws*g_ + gs*r_; src = 'sym'
                if None in (a, b, c): continue
                o = osc(k, R1); t0 = a + b + c
                rows.append(dict(R1=R1, R2=R2, prof=prof, k=k, a=a, b=b, c=c, osc=o, tot0=t0, tot=t0 + o, src=src))
                print(f"{R1} {R2} {prof} {k:3d} {src} | {a:.3g} {b:.3g} {c:.3g} {o:.3g} | {t0:.3g} {t0+o:.3g}")
print("wake sups r>=R1:", {R: wsup(R) for R in R1s + [100, 200, 400]})
print("k=0 box values (a):", {k: v for k, v in fft.items() if k.endswith('|a|0')})
json.dump(rows, open('px_summary.json', 'w'), indent=0)
