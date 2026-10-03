"""348: joint (A x S) block with the k=0 diagonal block replaced by a Theorem-A-calibrated operator (numpy float => IND).
Reuses joint346.build (exec of its header/build only).  Two A-block models:
  (M1) scalar transfer: L_A^{-1} = TAU * (one-mode inverse)  <=> K_AS scaled by TAU (OSCALE), structure of 346 kept;
  (M2) Hermite chain: NETA modes n=0..NETA-1, diagonal x d/dx + mu_n, mu_n = G + n/2, plus an internal c-pairing
       C_int = LOOP * diag(mu) * u u^T (u = normalised source profile, the WORST rank-one direction: the Neumann
       inflation 1/(1-LOOP) is realised exactly on the O16 source and on the O17 readout), O16 source and O17 readout on u.
       Then a TAU0 multiplier converts the chain's per-mode unit to Theorem A's readout unit (n0).
Outputs per (model, TAU): ell_0S, ell_S0, loop_rho, kappa (direct, = ||(K^-1)_AA - K_AA^-1||/||K_AA^-1||), G_joint_AS,
and Y-ratios  y_dir(r) = ||(K^-1 r)_A|| / ||K_AA^-1 r_A||  for smooth k=0 residual profiles r (b entering once).
usage: TAUS="1,2.89,11.06,17.67,25.8" NC=160 KUSE=3 python3 joint348.py sol.npz"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); A346 = os.path.join(os.path.dirname(HERE), 'a346')
src = open(os.path.join(A346, 'joint346.py')).read().split('nrm = lambda')[0]
os.environ.setdefault('OSCALE', '1'); ns = {'__file__': os.path.join(A346, 'joint346.py')}; sys.argv = [sys.argv[0], sys.argv[1]]
exec(src, ns); build, pos, ks = ns['build'], ns['pos'], ns['ks']
nrm = lambda M: float(np.max(np.abs(M).sum(1)))
NC = int(os.environ.get('NC', 160)); c = build(NC); N1 = c['N1']; x = c['x']; R0 = x[0]
K = np.linalg.solve(c['Ld'], c['J']); o = pos[0]*N1; iA = np.arange(o, o+N1); iS = np.array([i for i in range(K.shape[0]) if not (o <= i < o+N1)])
KAA, KAS, KSA, KSS = K[np.ix_(iA, iA)], K[np.ix_(iA, iS)], K[np.ix_(iS, iA)], K[np.ix_(iS, iS)]
TAUS = [float(t) for t in os.environ.get('TAUS', '1,2.89,11.06,17.67,25.8').split(',')]
s = x-R0; profs = {'const': np.ones(N1), 'x^-1/2': np.sqrt(R0/x), 'e^-s/2 (tau)': np.sqrt(R0/x), 'x^-1': R0/x, 'trace e^-2g1 s': np.exp(-2*4.75e-3*s)}
def measure(KAA, KAS, KSA, KSS, rA_list):
    KAAi = np.linalg.inv(KAA); KSSi = np.linalg.inv(KSS); n = KAA.shape[0]
    Kf = np.block([[KAA, KAS], [KSA, KSS]]); Ki = np.linalg.inv(Kf); a = slice(0, n); b_ = slice(n, None)
    l0S, lS0 = nrm(KAAi@KAS), nrm(KSSi@KSA); rho = float(max(abs(np.linalg.eigvals(KAAi@KAS@KSSi@KSA))))
    Sig = KSS-KSA@KAAi@KAS; srho = float(min(abs(np.linalg.eigvals(Sig)))); Sigi = np.linalg.inv(Sig)
    kap = nrm(Ki[a, a]-KAAi)/nrm(KAAi); kb = l0S*nrm(Sigi@KSA)
    yr = {k: float(np.max(abs(Ki[a, a]@r))/np.max(abs(KAAi@r))) for k, r in rA_list.items()}
    return dict(ell_0S=l0S, ell_S0=lS0, loop_norm=l0S*lS0, loop_rho=rho, Sigma_min_eig=srho, G_Sigma=nrm(Sigi), kappa=kap, kappa_bound=kb,
                G_AA=nrm(KAAi), G_joint_AS_rel=nrm(Ki[a, b_])/nrm(KAAi), L_S0_Sigma=nrm(Sigi@KSA), y_dir=yr)
out = dict(sol=sys.argv[1], NC=NC, K=len(ks), M1={}, M2={})
for t in TAUS:
    r = measure(KAA, t*KAS, KSA, KSS, profs); out['M1'][str(t)] = r
    print(f"[348 M1 TAU={t:6.2f}] l0S {r['ell_0S']:.4f} lS0 {r['ell_S0']:.4f} loop_rho {r['loop_rho']:.3e} min|eig Sig| {r['Sigma_min_eig']:.3f} "
          f"kappa {r['kappa']:.4f} (bnd {r['kappa_bound']:.3f}) gAS {r['G_joint_AS_rel']:.3f} y_dir " + " ".join(f"{k}:{v:.4f}" for k, v in r['y_dir'].items()), flush=True)
# ---- M2: Hermite chain block (NETA modes) with internal loop LOOP on the source direction ----
NETA, LOOP, G = int(os.environ.get('NETA', 6)), float(os.environ.get('LOOP', 0.888)), float(os.environ.get('GAP', 0.9709))
mu = G+0.5*np.arange(NETA); wsrc = np.ones(NETA)/np.sqrt(NETA)    # source/readout profile spread evenly over the chain (normalised)
I1 = np.eye(N1); D1 = KAA     # one-mode preconditioned block (= x d/dx + mu0 preconditioned: identity-like, zero trace row)
# block for mode n (preconditioned by the mu0 one-mode diagonal): (x D + mu_n)/(x D + mu0) ~ K_AA with mu-shift; build exactly:
tt, Dc = ns['cheb'](NC); Bd0 = np.diag(x)@Dc+ns['P'].MU0*I1; Bd0[0] = 0; Bd0[0, 0] = 1
blocks = []
for n in range(NETA):
    Bn = np.diag(x)@Dc+mu[n]*I1; Bn[0] = 0; Bn[0, 0] = 1; blocks.append(np.linalg.solve(Bd0, Bn))
KAA2 = np.zeros((NETA*N1, NETA*N1))
for n in range(NETA): KAA2[n*N1:(n+1)*N1, n*N1:(n+1)*N1] = blocks[n].real
Cint = -LOOP*np.outer(mu*wsrc, wsrc)                               # internal c-pairing (rank one), D^{-1}C_int = LOOP * diag(1) on u
Ci = np.kron(Cint, np.linalg.solve(Bd0, I1)); Ci[np.arange(0, NETA*N1, N1)] = 0   # keep trace rows
KAA2 = KAA2+Ci
KAS2 = np.kron(wsrc[:, None]*np.sqrt(NETA)*G, KAS)/np.sqrt(NETA)    # O16 source on u (per unit, mode-normalised by G)
KSA2 = np.kron(wsrc[None, :]*np.sqrt(NETA), KSA)/np.sqrt(NETA)      # O17 reads the u-component
pr2 = {k: np.kron(wsrc, v) for k, v in profs.items()}
base = measure(KAA2, KAS2, KSA2, KSS, pr2); infl = base['G_AA']
print(f"[348 M2 NETA={NETA} LOOP={LOOP}] chain inverse ||K_AA^-1|| = {infl:.3f} (one-mode 1.000; Neumann 1/(1-LOOP) = {1/(1-LOOP):.2f})", flush=True)
for t in [float(v) for v in os.environ.get('TAU0S', '1,2.89').split(',')]:
    r = measure(KAA2, t*KAS2, KSA2, KSS, pr2); out['M2'][str(t)] = r
    print(f"[348 M2 TAU0={t:5.2f}] l0S {r['ell_0S']:.4f} lS0 {r['ell_S0']:.4f} loop_rho {r['loop_rho']:.3e} min|eig Sig| {r['Sigma_min_eig']:.3f} "
          f"kappa {r['kappa']:.4f} (bnd {r['kappa_bound']:.3f}) gAS {r['G_joint_AS_rel']:.3f} y_dir " + " ".join(f"{k}:{v:.4f}" for k, v in r['y_dir'].items()), flush=True)
out['M2_chain_inverse'] = infl
json.dump(out, open(os.path.join(HERE, f"joint348_K{len(ks)//2}_n{NC}{os.environ.get('TAGX', '')}.json"), 'w'), indent=1)
