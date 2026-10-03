# 343: = a329/core329.py verbatim (output in a343/, TAGX tag)
"""329: block norms of (I-T)^{-1} on the CORE [0,S] in a RESOLVED single-channel lab representation (no channel split):
affine CGL with n nodes per harmonic (n >~ 1.2 |th_K| S/2 resolves every carrier up to |k| = KC, 322 §1), BS by the exact
xi-ODE matrices of 322 (L(0) = 0, R(S) = 0: the interface moments are data, Lemma 322.1), quadratic rows linearised at the
street329 pipeline solution (lab frame).  Gives G[k][l] = ||((I-T)^{-1})_{k,+-l}||_inf (W-sup norm, trace rows/cols excluded),
the 324 definition, for the split core 𝒦 -- the quantity 324 guessed (44.5).  Compare with street312's mapped-grid dump.
usage: KC=3 NCORE=320 python3 core329.py sol329_K3_N64_H0.25_Q0.npz      numpy float => IND."""
import os, sys, json, numpy as np
Z = np.load(sys.argv[1]); keys = [k for k in Z.files if k.startswith('ext_')]
KC = max(int(k.split('_')[1]) for k in keys); os.environ['KC'] = str(KC)
os.environ['MCH'] = str(max(abs(int(k.split('_')[2])) for k in keys if int(k.split('_')[1]) == 0))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'a329')); import street329 as P
n = int(os.environ.get('NCORE', 320)); S = float(Z['S']); ks = P.ks; R0 = P.R0
def lab(k, s):
    t, a = Z['t'], float(Z['a']); Lg = np.log1p(S/a); N1 = len(t); off = {b: i*N1 for i, b in enumerate(P.blocks)}
    T = P.bary(t, 2*np.log1p(s/a)/Lg-1); return sum(np.exp(-1j*P.om(k, m)*s)*(T@Z['w'][off[(k, m)]:off[(k, m)]+N1]) for m in P.chans[k])
j = np.arange(n+1); tt = np.cos(np.pi*j/n)[::-1]; c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j; c = c[::-1]*((-1)**n)
TT = tt[:, None]-tt[None, :]; D = (c[:, None]/c[None, :])/(TT+np.eye(n+1)); D -= np.diag(D.sum(1)); D *= 2/S
s = S*(1+tt)/2; x = R0+s; W = P.Wf(x); I = np.eye(n+1); N1 = n+1
Y = {k: lab(k, s) for k in ks}; y = {k: (Y[k] if k == 0 else Y[k]/W) for k in ks}
def bsop(k):
    t = P.th(k); Qx, Px, _ = P.QP(k, x, P.xi); Sop = np.zeros((N1, N1), complex)
    for iq, (q, wq) in enumerate(zip(P.xi, P.wxi)):
        if np.max(np.abs(wq*Qx[iq]))*np.max(np.abs(Px[iq])) < 1e-24: continue
        AL = D+(q+1j*t)*I; AL[0] = 0; AL[0, 0] = 1; AR = D-(q-1j*t)*I; AR[-1] = 0; AR[-1, -1] = 1
        BL = np.diag(Px[iq]).astype(complex); BL[0] = 0; BR = -np.diag(Px[iq]).astype(complex); BR[-1] = 0
        Sop += wq*Qx[iq][:, None]*.5*(np.linalg.solve(AR, BR)-np.linalg.solve(AL, BL))
    return Sop
pos = {k: b for b, k in enumerate(ks)}; Nt = len(ks)*N1; J = np.zeros((Nt, Nt), complex); Ld = np.zeros((Nt, Nt), complex)
rowsc = {k: (np.sqrt(R0*x) if k == 0 else W) for k in ks}; Wk = {k: (np.ones(N1) if k == 0 else W) for k in ks}
for k in ks:
    o = pos[k]*N1
    if k == 0: Bd = np.diag(x)@D+P.MU0*I; Bk = Bd.astype(complex)
    else:
        Bd = D+np.diag(P.gam(k)-1/(4*x)); C = P.Ck(k, x); el = P.ell(k, x)
        Bk = Bd+(W*C)[:, None]*((bsop(k)-np.diag(el))@np.diag(1/W))
    J[o:o+N1, o:o+N1] = Bk; Ld[o:o+N1, o:o+N1] = Bd
for k in ks:
    for jj in ks:
        l = k-jj
        if l not in pos: continue
        bt = P.beta(jj, l)
        if not bt: continue
        v = 2*bt*np.exp(1j*(P.th(jj)+P.th(l)-P.th(k))*s)*y[jj]*rowsc[k]/Wk[l]
        o, p = pos[k]*N1, pos[l]*N1; J[o+np.arange(N1), p+np.arange(N1)] -= v
for k in ks:
    o = pos[k]*N1; J[o] = 0; J[o, o] = 1; Ld[o] = 0; Ld[o, o] = 1
B = np.linalg.solve(J, Ld); Ldi = np.linalg.inv(Ld); trc = {pos[k]*N1 for k in ks}
def blk(Mx, k, l):
    r = [i for i in range(pos[k]*N1, pos[k]*N1+N1) if i not in trc]; cc = [i for i in range(pos[l]*N1, pos[l]*N1+N1) if i not in trc]
    return float(np.max(np.abs(Mx[np.ix_(r, cc)]).sum(1)))
G = [[sum(blk(B, k, ll) for ll in {l, -l}) for l in range(KC+1)] for k in range(KC+1)]
Gd = {k: blk(Ldi, k, k) for k in range(KC+1)}; m = np.ones(Nt, bool); m[list(trc)] = False
Ghat = float(np.max(np.abs(B[np.ix_(m, m)]).sum(1))); Jinv = float(np.max(np.abs(np.linalg.inv(J)).sum(1)))
print(f"[329 core] resolved single-channel core [0,{S:g}], n={n}/harmonic, K={KC}: Ghat = {Ghat:.4g}, ||J^-1|| = {Jinv:.4g}; Gdiag_core " +
      ", ".join(f"{k}:{v:.4g}" for k, v in Gd.items()))
for k in range(KC+1): print(f"   G[{k}][l] = " + " ".join(f"{v:9.4g}" for v in G[k]))
json.dump(dict(n=n, S=S, KC=KC, Ghat=Ghat, Jinv=Jinv, Gblk=G, Gdiag_core=Gd), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"core329_K{KC}_n{n}" + ("_eta" if P.ETA == "global" else "") + os.environ.get("TAGX", "") + ".json"), 'w'), indent=1)
