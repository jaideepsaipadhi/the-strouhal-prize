"""361 far half of the border loop: unit trace injection at x=R0 in harmonic k -> far joint solve (346 operator, incl. k=0 and
   O16/O17) -> Lemma 322.1 back-reaction amplitude felt at the core side
       b_k = |C_k(R0) * sum_xi w_xi Q_xi(R0) 1/2 R_xi(R0)|   (pipeline units, per unit trace),  k=0: |x h0'(R0)|.
   Compare 349's far-side proxy ||X_Kr|| = 0.056*0.94 = 0.053.  numpy => IND.
usage (from scripts/): TRACE_JSON=a346/trace346_r280.json CN=0.544 KUSE=3 python3 a361/loop361.py a346/sol329_K3_N64_H0.25_Q0_eta_r280prop.npz"""
import os, sys, json, numpy as np
os.environ['FINE'] = '0'; HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, '..', 'a346', 'joint346.py')).read().split('c = build(NCo)')[0])
out = {}
for n in (80, 160, 320):
    c = build(n); N1 = c['N1']; s = c['s']; x = c['x']; W = P.Wf(x); tt, D = cheb(n); I = np.eye(N1)
    r = {}
    for k in [kk for kk in ks if kk >= 0]:
        o = pos[k]*N1; e = np.zeros(len(ks)*N1, complex); e[o] = 1; h = np.linalg.solve(c['J'], e)
        if k == 0:
            r['0'] = float(abs(x[0]*(D[0]@h[o:o+N1]))); continue
        t = P.th(k); Qx, Px, _ = P.QP(k, x, P.xi); br = 0
        for iq, q in enumerate(P.xi):
            AR = D-(q-1j*t)*I; AR[-1] = 0; AR[-1, -1] = 1; BR = -np.diag(Px[iq]).astype(complex); BR[-1] = 0
            Rq = np.linalg.solve(AR, BR@(h[o:o+N1]/W))[0]; br += 0.5*P.wxi[iq]*Qx[iq][0]*Rq
        r[str(k)] = float(abs(br*P.Ck(k, x[:1])[0]))
        r[f'{k}_supresp'] = float(np.max(np.abs(h)))
    out[n] = r; print(n, r, flush=True)
json.dump(out, open(os.path.join(HERE, 'loop361.json'), 'w'), indent=1)
