"""D2 test: is the K-block norm majorant of the deflated error operator E_DEF contractive?
usage: python3 d2_majorant.py N K m [pmax=8]   (same state construction as lowk_test)"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lowk_lib as L, spec_core, spec_newton as SN
N, K, m = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); pmax = int(sys.argv[4]) if len(sys.argv) > 4 else 8
ORB = os.environ.get('ORB', '/root/cyl/prod/orbit65_N24_Np25_K2.npy')
N0, K0 = int(os.environ.get('N0', 24)), int(os.environ.get('K0', 2)); S0 = spec_core.Spec(N0, N0+1, K0); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x = SN.S_proj(S, spec_core.prolong(S0, np.load(ORB), S))
o = S.unpack(x)[1]; Ho = np.fft.fft(o, axis=0)/S.NT; w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
t = time.time(); D = L.build(S, x, ph); Jb = L.bordered(D); BJ = L.BlockSolver(D, 0); n = D['n']; Nn = n+3
print("n=%d  build %.0fs" % (n, time.time()-t), flush=True)
for mm in ([0] + [m]):
    if mm == 0: Eop = lambda v: v - BJ.solve(Jb @ v); nm = 'BJ'
    else: Eo, nc, _ = L.deflation_E(D, Jb, BJ, mm); Eop = Eo.matvec; nm = 'DEF m=%d' % mm
    t = time.time(); E = np.empty((Nn, Nn))
    for c in range(Nn): e = np.zeros(Nn); e[c] = 1; E[:, c] = Eop(e)
    # block partition: harmonics k=0..K (border folded into k=0)
    sl = [np.r_[np.arange(D['off'][0], D['off'][0]+D['sz'][0]), np.arange(n, Nn)]] + \
         [np.arange(D['off'][k], D['off'][k]+D['sz'][k]) for k in range(1, K+1)]
    bn = lambda X: np.array([[np.linalg.norm(X[np.ix_(a, b)], 2) for b in sl] for a in sl])
    M = bn(E); rM = max(abs(np.linalg.eigvals(M))); rE = max(abs(np.linalg.eigvals(E)))
    print("\n[%s] dense E %.0fs   rho(E)=%.3f   rho(majorant M)=%.3f   ||E||_2=%.2e" % (nm, time.time()-t, rE, rM, np.linalg.norm(E, 2)), flush=True)
    print("  M (block 2-norms):"); [print("   " + " ".join("%9.2e" % v for v in row)) for row in M]
    P = np.eye(Nn)
    for p in range(1, pmax+1):
        P = E @ P; Mp = bn(P)
        print("  p=%2d  ||E^p||_2=%.3e  max colsum(M_p)=%.3e  max colsum(M^p)=%.3e" % (p, np.linalg.norm(P, 2), Mp.sum(0).max(), np.linalg.matrix_power(M, p).sum(0).max()), flush=True)
