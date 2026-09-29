"""81 §1.4: drag-loop gain s_D = C_DD - V_D L0^-1 U_D of the k=0 block, vs N, on several source states.
FLOAT, sandbox, collocation (spec_core rdeal copy at /tmp/rd), INDICATIVE.
  python3 bl_drag_loop.py SRC N [Np]      SRC in {o24 (orbit65_N24_Np25_K2, raw r1=0), o40 (orbit65_N40_Np49_K3), zero (fields 0, same D/Om/Re)}
L0 depends only on the time mean (quadratic nonlinearity), so K=1 is used."""
import sys, os, time, numpy as np, scipy.linalg as sla
for p in ('/root/cyl/prod', '/root/cyl/prod/final_proof/scripts', '/tmp/rd'): sys.path.insert(0, p)
import spec_core; assert getattr(spec_core.Spec, 'RDEALIAS', False)
import lowk_lib as L
src, N = sys.argv[1], int(sys.argv[2]); Np = int(sys.argv[3]) if len(sys.argv) > 3 else N+1
srcs = {'o24': ('/root/cyl/prod/orbit65_N24_Np25_K2.npy', (24, 25, 2)), 'o40': ('/root/cyl/prod/orbit65_N40_Np49_K3.npy', (40, 49, 3)),
        'zero': ('/root/cyl/prod/orbit65_N40_Np49_K3.npy', (40, 49, 3))}
f, sh = srcs[src]
S0 = spec_core.Spec(*sh); S = spec_core.Spec(N, Np, 1)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x0 = np.load(f)
if src == 'zero':
    p, o, Dg, Om, Re = S0.unpack(x0); x0 = S0.pack(0*p, 0*o, Dg, Om, Re)
x = spec_core.prolong(S0, x0, S)
p, o, Dg, Om, Re = S.unpack(x); Ho = np.fft.fft(o, axis=0)/S.NT
w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np; w1 = 0.5*(w1 + w1[:, rv]); nw = np.vdot(w1, w1).real
ph = (w1/nw).ravel() if nw > 0 else np.ones(w1.size)/w1.size
t0 = time.time(); D = L.build(S, x, ph); A, U, V, C = D['A'], D['U'], D['V'], D['C']
o0 = slice(D['off'][0], D['off'][0]+D['sz'][0]); L0 = A[o0, o0]; UD = U[o0, 0]; VD = V[0, o0]
sv = sla.svdvals(L0); z = np.linalg.solve(L0, UD); g = VD @ z; sD = C[0, 0] - g
M = np.block([[L0, UD[:, None]], [VD[None, :], np.array([[C[0, 0]]])]]); svb = sla.svdvals(M)
# isolated mode: right singular vector of L0, and its overlap with U_D / V_D
Uu, s_, Vt = sla.svd(L0); vmin, umin = Vt[-1], Uu[:, -1]
F = S.resid(x, 'fixRe', 0.0, ph, 65.0)
print("RES %s N%d Np%d: |F|inf=%.2e D=%.4f  smin(L0)=%.2e next %.2e  VD L0^-1 UD=%+.4f  s_D=%+.4e  smin(bord)=%.2e  |L0^-1UD|=%.2e  "
      "|umin.UD|/|UD|=%.2e |VD.vmin|/|VD|=%.2e  (%.0fs)" % (src, N, Np, np.abs(F).max(), Dg, sv[-1], sv[-2], g, sD, svb[-1],
      np.abs(z).max(), abs(umin @ UD)/np.linalg.norm(UD), abs(VD @ vmin)/np.linalg.norm(VD), time.time()-t0), flush=True)
