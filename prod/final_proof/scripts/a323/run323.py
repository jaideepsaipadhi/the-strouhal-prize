"""323 tables: residual / self-convergence vs n, OLD (312/319) vs NEW (street323), linear street rows (Q off), model inputs.
   metrics: TRUE = sup over s in [0,SR] of the pointwise residual of the CONTINUOUS operator (GL16 panels h=4, exact exp scan, sources to 2e4)
            K2N  = 312/319 'Y_K'-type: residual of the n-solution on the 2n discretisation, propagated by (D + diag)^{-1}
            ERR  = sup_s |Y_n - Y_best| on [0,SR] (self-convergence; best = largest n of the same method) """
import sys, time, json, numpy as np
from common323 import *
import street323 as st
OUT = {}; SR = 4700.0
def k2n_old(k, n, so):
    s2 = old_solve(k, 2*n); B2 = s2['B'].copy(); y2 = so['Yfun'](s2['s']); r = B2@y2; r[0] = y2[0]-AMP[k]
    t, Dt = cgl(2*n); idx = np.arange(2*n, 0, -1); tt = t[idx]; s = s2['s']; x = R0+s
    L = ((1-tt)**2/600.0)[:, None]*Dt[np.ix_(idx, idx)]+np.diag(gam(k)-1/(4*x)+0j); L[0] = 0; L[0, 0] = 1
    return float(np.abs(np.linalg.solve(L, r)).max())
def k2n_new(k, n, S, so, G2):
    Nu, N1 = G2['Nu'], G2['N1']; z = np.concatenate([so['ufun'](G2['su']), so['vfun'](G2['s'])])
    r = G2['A']@z-G2['b']; x = R0+G2['s']; xu = R0+G2['su']
    Lu = G2['Du']+np.diag(gam(k)-1/(4*xu)+0j); Lu[0] = 0; Lu[0, 0] = 1; Lu[0] = Lu[0]  # BC row: u(0)+v(0)
    Lv = G2['D']+np.diag(-1j*th(k)+gam(k)-1/(4*x))
    return float(max(np.abs(np.linalg.solve(Lu, r[:Nu])).max(), np.abs(np.linalg.solve(Lv, r[Nu:])).max()))
for k in [1, 2, 3]:
    sp = np.linspace(0, SR, 9401)
    # OLD
    old = {}; rows = []
    for n in [32, 64, 128, 256, 320]:
        t0 = time.time(); so = old_solve(k, n); e, r = true_residual(k, so['Yfun'], so['dYfun'], S=20000.0, h=4.0)
        m = e <= SR; old[n] = so['Yfun'](sp); rows.append([n, float(np.abs(r[m]).max()), float(e[m][np.argmax(np.abs(r[m]))]), k2n_old(k, n, so) if n <= 256 else None])
        print(f"k={k} OLD n={n} TRUE {rows[-1][1]:.2e} (s={rows[-1][2]:.0f}) K2N {rows[-1][3]} [{time.time()-t0:.0f}s]", flush=True)
    for row in rows: d = np.abs(old[row[0]]-old[320]); row += [float(d.max()), float(sp[np.argmax(d)])]
    OUT[f'old_k{k}'] = rows
    # NEW, S = 2e4 (same source range as OLD) for TRUE; X = 2000 / 5000 for self-convergence
    new = {}; rows = []
    for n in [16, 24, 32, 48, 64, 96]:
        t0 = time.time(); G = st.build(k, n, 20000.0); so = st.solve(G); e, r = true_residual(k, so['Yfun'], so['dYfun'], S=20000.0, h=4.0)
        m = e <= SR; new[n] = so['Yfun'](sp)
        k2 = k2n_new(k, n, 20000.0, so, st.build(k, 2*n, 20000.0)) if n <= 48 else None
        rows.append([n, float(np.abs(r[m]).max()), float(e[m][np.argmax(np.abs(r[m]))]), k2])
        print(f"k={k} NEW(S=2e4) n={n} TRUE {rows[-1][1]:.2e} (s={rows[-1][2]:.0f}) K2N {k2} [{time.time()-t0:.0f}s]", flush=True)
    for row in rows: d = np.abs(new[row[0]]-new[96]); row += [float(d.max()), float(sp[np.argmax(d)])]
    OUT[f'new_k{k}'] = rows
    OUT[f'old_vs_new_k{k}'] = {str(n): [float(np.abs(old[n]-new[96]).max()), float(sp[np.argmax(np.abs(old[n]-new[96]))])] for n in old}
    print(f"k={k} |OLD_n - NEW_96|:", OUT[f'old_vs_new_k{k}'], flush=True)
    for X in [2000.0, 5000.0]:
        S = X-R0; sq = np.linspace(0, S, 6001); Ys = {}
        for n in [16, 24, 32, 48, 64, 96]: Ys[n] = st.solve(st.build(k, n, S))['Yfun'](sq)
        OUT[f'conv_k{k}_X{int(X)}'] = {str(n): float(np.abs(Ys[n]-Ys[96]).max()) for n in [16, 24, 32, 48, 64]}
        OUT[f'X{int(X)}_vs_2e4_k{k}'] = float(np.abs(Ys[96][sq <= S-300]-st.solve(st.build(k, 96, 20000.0))['Yfun'](sq[sq <= S-300])).max())
        print(f"k={k} X={X} self-conv:", OUT[f'conv_k{k}_X{int(X)}'], " |Y_X - Y_2e4| on [0,S-300]:", OUT[f'X{int(X)}_vs_2e4_k{k}'], flush=True)
    json.dump(OUT, open('run323.json', 'w'), indent=1)
