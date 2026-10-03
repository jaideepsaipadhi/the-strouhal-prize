"""346: the JOINT (group-A k=0 wake on x>=R0) x (street |k|<=K) operator of the street329 pipeline solution, measured as ONE block.
Operator: the core329/fac343 lab-frame construction (verbatim build(), imported logic) on [0,S], harmonics ks = -K..K INCLUDING k = 0:
   K := Ld^{-1} J  (preconditioned, = I - T on zero traces), blocks A = {k = 0 rows/cols}, S = {k != 0}.
   K_AS = O16 (street -> k=0 Reynolds forcing, beta(j,-j) ~ kap0*CN),  K_SA = O17 (k=0 -> street, beta(0,l) ~ sig).
Measured (max-row-sum norms in the pipeline's own units: k=0 unweighted / k!=0 W-weighted -- NOT Theorem A's similarity norm => IND):
   ell_0S = ||K_AA^-1 K_AS||, ell_S0 = ||K_SS^-1 K_SA||      (small-gain O16, O17 with the exact street inverse)
   loop_norm = ell_0S*ell_S0 (what the small-gain route needs < 1-r), loop_rho = rho(K_AA^-1 K_AS K_SS^-1 K_SA) (true loop eigenvalue)
   Sigma = K_SS - K_SA K_AA^-1 K_AS (Schur), ||Sigma^-1||, L_S0^Sigma = ||Sigma^-1 K_SA||
   kappa = ||(K^-1)_AA - K_AA^-1|| / ||K_AA^-1||   (the A-block inverse inflation: b_J = b (1 + kappa))
   Z_J (Sloan two-grid, coarse n_c vs fine 2n_c, A = Pi A_c R + (I - Pi R)) split by row block: Z_J[A rows], Z_J[S rows], and the Sigma-only
   defect Z_Sigma (street rows/cols after eliminating k=0 exactly at each level).
SCALE: env OSCALE (multiplies K_AS, i.e. c_N) and ISCALE (multiplies K_SA) for calibration to the assembly's T1/T2.
usage: NC=160 [CN=0.544] python3 joint346.py sol.npz   numpy float => IND."""
import os, sys, json, time, numpy as np
t0 = time.time()
Z = np.load(sys.argv[1]); keys = [k for k in Z.files if k.startswith('ext_')]
KCs = max(int(k.split('_')[1]) for k in keys); KU = int(os.environ.get('KUSE', KCs)); os.environ['KC'] = str(KCs)
os.environ['MCH'] = str(max(abs(int(k.split('_')[2])) for k in keys if int(k.split('_')[1]) == 0))
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'a329')); import street329 as P
S = float(Z['S']); R0 = P.R0; NCo = int(os.environ.get('NC', 160)); ks = [k for k in P.ks if abs(k) <= KU]; pos = {k: b for b, k in enumerate(ks)}
OS_, IS_ = float(os.environ.get('OSCALE', 1.0)), float(os.environ.get('ISCALE', 1.0)); FINE = int(os.environ.get('FINE', 1))
def lab_int(k, s):
    t, a = Z['t'], float(Z['a']); Lg = np.log1p(S/a); N1 = len(t); off = {b: i*N1 for i, b in enumerate(P.blocks)}
    T = P.bary(t, 2*np.log1p(s/a)/Lg-1); return sum(np.exp(-1j*P.om(k, m)*s)*(T@Z['w'][off[(k, m)]:off[(k, m)]+N1]) for m in P.chans[k])
def cheb(n):
    j = np.arange(n+1); tt = np.cos(np.pi*j/n)[::-1]; c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j; c = c[::-1]*((-1)**n)
    TT = tt[:, None]-tt[None, :]; D = (c[:, None]/c[None, :])/(TT+np.eye(n+1)); D -= np.diag(D.sum(1)); return tt, D*2/S
def build(n):   # fac343.build verbatim, plus O16/O17 scaling
    tt, D = cheb(n); s = S*(1+tt)/2; x = R0+s; W = P.Wf(x); I = np.eye(n+1); N1 = n+1
    y = {k: (lab_int(k, s) if k == 0 else lab_int(k, s)/W) for k in ks}
    def bsop(k):
        t = P.th(k); Qx, Px, _ = P.QP(k, x, P.xi); Sop = np.zeros((N1, N1), complex)
        for iq, (q, wq) in enumerate(zip(P.xi, P.wxi)):
            if np.max(np.abs(wq*Qx[iq]))*np.max(np.abs(Px[iq])) < 1e-24: continue
            AL = D+(q+1j*t)*I; AL[0] = 0; AL[0, 0] = 1; AR = D-(q-1j*t)*I; AR[-1] = 0; AR[-1, -1] = 1
            BL = np.diag(Px[iq]).astype(complex); BL[0] = 0; BR = -np.diag(Px[iq]).astype(complex); BR[-1] = 0
            Sop += wq*Qx[iq][:, None]*.5*(np.linalg.solve(AR, BR)-np.linalg.solve(AL, BL))
        return Sop
    Nt = len(ks)*N1; J = np.zeros((Nt, Nt), complex); Ld = np.zeros((Nt, Nt), complex)
    rowsc = {k: (np.sqrt(R0*x) if k == 0 else W) for k in ks}; Wk = {k: (np.ones(N1) if k == 0 else W) for k in ks}
    for k in ks:
        o = pos[k]*N1
        if k == 0: Bd = np.diag(x)@D+P.MU0*I; Bk = Bd.astype(complex)
        else:
            Bd = D+np.diag(P.gam(k)-1/(4*x)); Bk = Bd+(W*P.Ck(k, x))[:, None]*((bsop(k)-np.diag(P.ell(k, x)))@np.diag(1/W))
        J[o:o+N1, o:o+N1] = Bk; Ld[o:o+N1, o:o+N1] = Bd
    for k in ks:
        for jj in ks:
            l = k-jj
            if l not in pos or not P.beta(jj, l): continue
            sc = OS_ if (k == 0 and l != 0) else (IS_ if (k != 0 and l == 0) else 1.0)
            v = sc*2*P.beta(jj, l)*np.exp(1j*(P.th(jj)+P.th(l)-P.th(k))*s)*y[jj]*rowsc[k]/Wk[l]
            o, p = pos[k]*N1, pos[l]*N1; J[o+np.arange(N1), p+np.arange(N1)] -= v
    for k in ks:
        o = pos[k]*N1; J[o] = 0; J[o, o] = 1; Ld[o] = 0; Ld[o, o] = 1
    return dict(tt=tt, s=s, x=x, J=J, Ld=Ld, N1=N1)
nrm = lambda M: float(np.max(np.abs(M).sum(1))) if M.size else 0.0
def split(N1):
    iA = np.arange(pos[0]*N1, pos[0]*N1+N1); iS = np.array([i for i in range(len(ks)*N1) if not (pos[0]*N1 <= i < pos[0]*N1+N1)]); return iA, iS
c = build(NCo); N1 = c['N1']; iA, iS = split(N1)
K = np.linalg.solve(c['Ld'], c['J']); KAA, KAS, KSA, KSS = K[np.ix_(iA, iA)], K[np.ix_(iA, iS)], K[np.ix_(iS, iA)], K[np.ix_(iS, iS)]
KAAi = np.linalg.inv(KAA); KSSi = np.linalg.inv(KSS); Ki = np.linalg.inv(K)
l0S = nrm(KAAi@KAS); lS0 = nrm(KSSi@KSA); loopM = KAAi@KAS@KSSi@KSA; rho_loop = float(max(abs(np.linalg.eigvals(loopM))))
Sig = KSS-KSA@KAAi@KAS; Sigi = np.linalg.inv(Sig); LS0sig = nrm(Sigi@KSA)
gA0, gS0, gSig, gJ = nrm(KAAi), nrm(KSSi), nrm(Sigi), nrm(Ki); kappa = nrm(Ki[np.ix_(iA, iA)]-KAAi)/gA0; kap_prod = l0S*LS0sig
res = dict(sol=sys.argv[1], K=KU, nc=NCo, CN=P.M.CN if hasattr(P.M, 'CN') else None, OSCALE=OS_, ISCALE=IS_, ell_0S=l0S, ell_S0=lS0, loop_norm=l0S*lS0,
           loop_rho=rho_loop, G_AA=gA0, G_SS=gS0, G_Sigma=gSig, G_joint=gJ, L_S0_Sigma=LS0sig, kappa=kappa, kappa_bound=kap_prod,
           G_joint_AA=nrm(Ki[np.ix_(iA, iA)]), G_joint_SA=nrm(Ki[np.ix_(iS, iA)]), G_joint_AS=nrm(Ki[np.ix_(iA, iS)]))
print(f"[346 joint] K={KU} n_c={NCo} CN={res['CN']} OSCALE={OS_} ISCALE={IS_}: ell_0S={l0S:.4g} ell_S0={lS0:.4g} loop_norm={l0S*lS0:.4g} loop_rho={rho_loop:.4g}"
      f"  ||K_AA^-1||={gA0:.4g} ||K_SS^-1||={gS0:.4g} ||Sigma^-1||={gSig:.4g} ||K^-1||={gJ:.4g}  L_S0^Sigma={LS0sig:.4g}  kappa={kappa:.4g} (bound ell_0S*L_S0^Sig={kap_prod:.4g})"
      f"  [{time.time()-t0:.0f}s]", flush=True)
if FINE:
    f = build(2*NCo); Pi1, R1 = P.bary(c['tt'], f['tt']), P.bary(f['tt'], c['tt']); nb = len(ks)
    Pi = np.kron(np.eye(nb), Pi1); R = np.kron(np.eye(nb), R1); Kf = np.linalg.solve(f['Ld'], f['J']); Nf = len(Pi)
    Aop = Pi@np.linalg.solve(c['J'], c['Ld'])@R+np.eye(Nf)-Pi@R; E = np.eye(Nf)-Aop@Kf; del Aop
    # iterated Sloan (305 sec.3.1): A_it = I + Pi A_c R T, T = I - K  =>  E_it = (I - Pi A_c R K_f) T_f  (second order: T smooths)
    Tf = np.eye(Nf)-Kf; PAR = Pi@np.linalg.solve(c['J'], c['Ld'])@R; E_it = Tf-PAR@Kf@Tf; del PAR, Tf
    fA_, fS_ = split(f['N1']); Zit = nrm(E_it); Zit_b = {a+b: nrm(E_it[np.ix_(ia, ib)]) for a, ia in (('A', fA_), ('S', fS_)) for b, ib in (('A', fA_), ('S', fS_))}
    Nf1 = f['N1']; perk = {str(k): nrm(E_it[pos[k]*Nf1:(pos[k]+1)*Nf1]) for k in ks if k >= 0}; print("   Z_it per-k row: " + " ".join(f"k={k}:{v:.3g}" for k, v in perk.items()), flush=True)
    res_it = dict(Z_it_perk=perk, Z_it=Zit, Z_it_Arows=nrm(E_it[fA_]), Z_it_Srows=nrm(E_it[fS_]), Z_it_blocks=Zit_b); del E_it
    print(f"[346 joint] iterated Sloan n_c={NCo}/n_f={2*NCo}: Z_it={Zit:.4g} (A rows {res_it['Z_it_Arows']:.3g}, S rows {res_it['Z_it_Srows']:.3g}; "
          + " ".join(f"{k} {v:.3g}" for k, v in Zit_b.items()) + ")", flush=True)
    fA, fS = split(f['N1']); ZJ = nrm(E); ZJ_A = nrm(E[fA]); ZJ_S = nrm(E[fS]); ZJ_AA, ZJ_AS, ZJ_SA, ZJ_SS = (nrm(E[np.ix_(a, b)]) for a in (fA, fS) for b in (fA, fS))
    # Sigma-only Sloan defect (k=0 eliminated exactly at both levels; Pi/R on the street harmonics only)
    KfAAi = np.linalg.inv(Kf[np.ix_(fA, fA)]); Sf = Kf[np.ix_(fS, fS)]-Kf[np.ix_(fS, fA)]@KfAAi@Kf[np.ix_(fA, fS)]
    PiS = np.kron(np.eye(nb-1), Pi1); RS = np.kron(np.eye(nb-1), R1); AS = PiS@Sigi@RS+np.eye(len(PiS))-PiS@RS; ZSig = nrm(np.eye(len(PiS))-AS@Sf)
    KfSSi_c = KSSi; ASS = PiS@KfSSi_c@RS+np.eye(len(PiS))-PiS@RS; ZSS = nrm(np.eye(len(PiS))-ASS@Kf[np.ix_(fS, fS)])
    res.update(**res_it); res.update(nf=2*NCo, Z_J=ZJ, Z_J_Arows=ZJ_A, Z_J_Srows=ZJ_S, Z_J_blocks=dict(AA=ZJ_AA, AS=ZJ_AS, SA=ZJ_SA, SS=ZJ_SS), Z_Sigma=ZSig, Z_SS_streetonly=ZSS)
    print(f"[346 joint] Sloan n_c={NCo}/n_f={2*NCo}: Z_J={ZJ:.4g} (A rows {ZJ_A:.3g}, S rows {ZJ_S:.3g}; blocks AA {ZJ_AA:.3g} AS {ZJ_AS:.3g} SA {ZJ_SA:.3g} SS {ZJ_SS:.3g})"
          f"  Z_Sigma={ZSig:.4g}  Z_SS(street-only, k=0 frozen)={ZSS:.4g}  [{time.time()-t0:.0f}s]", flush=True)
tag = os.environ.get('TAGX', '')
json.dump(res, open(os.path.join(HERE, f"joint346_K{KU}_n{NCo}{tag}.json"), 'w'), indent=1, default=str)
