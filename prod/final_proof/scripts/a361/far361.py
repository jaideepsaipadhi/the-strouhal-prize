"""361 far side: the street329 joint (k=0 + |k|<=K) operator of 346 with its x=R0 interface BORDER made explicit.
 border-in  (core -> far) U_f : per harmonic k: trace injection (row 0) + n_xi incoming left-moment columns (Lemma 322.1 / Ifc form);
                                 k = 0: trace injection only (MODEL: one-mode k=0 rows; F_h / flux rows absent).
 border-out (far -> core) P_f : per k != 0: right-going moments R_xi(R0) = e_0^T AR^-1 BR (322.1 back-reaction ingredients);
                                 k = 0: x h_0'(R0) (flux-like readout, MODEL).
 N_f(n) = P_f J(n)^-1 U_f (the far 'DtN-Jacobian' in border coordinates; border vars normalised to unit injection).
 DtN-Jacobian defect := ||N_f(n_c) - N_f(n_f)||  (coarse numerical vs fine reference, max-row-sum).
 Also the Sloan defect of the far block (iterated form) on the border-relevant columns.  numpy => IND.
usage: NC=80 python3 far361.py ../a346/sol329_K3_N64_H0.25_Q0_eta_r280prop.npz"""
import os, sys, json, numpy as np
os.environ['FINE'] = '0'
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a346', 'joint346.py')).read().split('c = build(NCo)')[0]
sys.argv = [sys.argv[0]] + sys.argv[1:]; __file__x = __file__; exec(src)
NXI = int(os.environ.get('NXIB', 0))   # 0 => all kept xi
def border(n):
    c = build(n); N1 = c['N1']; s = c['s']; x = c['x']; W = P.Wf(x); tt, D = cheb(n); I = np.eye(N1)
    cols, rows, lab = [], [], []
    for k in ks:
        o = pos[k]*N1; e = np.zeros(len(ks)*N1, complex); e[o] = 1; cols.append(e); lab.append((k, 'tr'))
        if k == 0:
            r = np.zeros(len(ks)*N1, complex); r[o:o+N1] = (x*D[0])  # x h0'(R0)
            rows.append(r/np.abs(r).sum()); continue
        t = P.th(k); Qx, Px, _ = P.QP(k, x, P.xi)
        keep = [iq for iq in range(len(P.xi)) if np.max(np.abs(P.wxi[iq]*Qx[iq]))*np.max(np.abs(Px[iq])) > 1e-24]
        if NXI: keep = keep[:NXI]
        for iq in keep:
            q = P.xi[iq]
            col = np.zeros(len(ks)*N1, complex); v = (W*P.Ck(k, x))*0.5*P.wxi[iq]*Qx[iq]*np.exp(-(q+1j*t)*s); v[0] = 0
            col[o:o+N1] = v/np.abs(v).max(); cols.append(col); lab.append((k, iq))
            AR = D-(q-1j*t)*I; AR[-1] = 0; AR[-1, -1] = 1; BR = -np.diag(Px[iq]).astype(complex); BR[-1] = 0
            r = np.zeros(len(ks)*N1, complex); rr = np.linalg.solve(AR, BR)[0]/W; r[o:o+N1] = rr/max(np.abs(rr).sum(), 1e-300); rows.append(r)
    U = np.array(cols).T; Pf = np.array(rows)
    Nf = Pf@np.linalg.solve(c['J'], U)
    return c, U, Pf, Nf, lab
nrm = lambda M: float(np.max(np.abs(M).sum(1)))
cc, Uc, Pc, Nc, lab = border(NCo); ff, Uf, Pf_, Nff, lab2 = border(2*NCo)
dN = Nc-Nff
res = dict(nc=NCo, nf=2*NCo, K=KU, n_border_in=Uc.shape[1], n_border_out=Pc.shape[0], N_f_norm=nrm(Nff), N_f_coarse_norm=nrm(Nc),
           dtn_defect_abs=nrm(dN), dtn_defect_rel=nrm(dN)/nrm(Nff),
           dtn_defect_perk={str(k): nrm(dN[[i for i, r in enumerate(Pc) if np.any(r[pos[k]*cc['N1']:(pos[k]+1)*cc['N1']])]]) for k in ks if k >= 0},
           cond_Jf=float(np.linalg.cond(ff['J'])), invJf=nrm(np.linalg.inv(ff['J'])))
print(json.dumps(res), flush=True)
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__x)), f'far361_n{NCo}.npz'), Nf=Nff, Nc=Nc, lab=np.array([str(l) for l in lab]))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__x)), f'far361_n{NCo}.json'), 'w'), indent=1)
