"""68: for the hybrid 'core k<=kc exact, above per-window exact' splitting at larger K, compute
rho(E) (true), Perron rho(|E|) (= inf over positive diagonal scalings of ||E||_inf, i.e. the best any diagonally
weighted sup/l1 norm can do), ||E||_2, and rho of the E restricted to the high block (core rows/cols dropped).
usage: SPEC_CORE_DIR=.. R1=0.044 python3 d2b_perron.py N K kc1,kc2,.. [w]"""
import sys, os, numpy as np
sys.argv, _a = sys.argv[:3] + ['none'], sys.argv
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'd2b_test.py')).read().split("t = time.time(); Ji = np.linalg.inv(Jb)")[0])
kcs = [int(v) for v in _a[3].split(',')]; w = int(_a[4]) if len(_a) > 4 else 1
def perron(B, it=3000):
    v = np.ones(B.shape[0])
    for _ in range(it): y = B @ v; v = y/y.max() + 1e-12
    return (B @ v / v).max()
for kc in kcs:
    Ws = [list(range(kc+1))]; k = kc+1
    while k <= K: Ws.append(list(range(k, min(k+w, K+1)))); k += w
    P = np.zeros_like(Jb)
    for Wd in Ws:
        ii = np.concatenate([blocks[k] for k in Wd]); P[np.ix_(ii, ii)] = Jb[np.ix_(ii, ii)]
    E = np.eye(Nn) - np.linalg.solve(P, Jb)
    hi = np.concatenate([blocks[k] for k in range(kc+1, K+1)]); Eh = E[np.ix_(hi, hi)]
    ev = np.abs(np.linalg.eigvals(E)).max()
    print("kc=%2d w=%d  rho(E)=%.3f  Perron|E|=%.3e  ||E||_2=%.2e | high-high block: rho=%.3f Perron=%.3e  ||E_hh||_X=%.2e" % (
        kc, w, ev, perron(np.abs(E)), np.linalg.norm(E, 2), np.abs(np.linalg.eigvals(Eh)).max(), perron(np.abs(Eh)),
        Xn_sub(E[np.ix_(hi, hi)], list(range(kc+1, K+1)), list(range(kc+1, K+1)))), flush=True)
