"""s3r_press.py -- 138 §1: boundary-vorticity pressure pi on S1 with the DtN (transparent) edge, parametrised in R2.
Lemma 138-P: with the exact-DtN edge the model exterior (Oseen-e1 beyond R2) has harmonic, decaying pressure, so pi is the
EXTERIOR-harmonic function with Neumann data nu d_theta omega at r = 1 and NO edge datum:
   pi_m = b_m r^{-|m|},  |b_m| = nu |omega_m(1)|,   ||grad pi||_{L2(S1)} <= nu * gam(rc', rc)/rc' * ||omega(1,.)||_{L2(dth)},
   gam = sqrt(1 - (rc'/rc)^2)   (exact max over |m| >= 1 of |m|(rc'^{-2|m|} - rc^{-2|m|}) * rc'^2, attained at |m| = 1).
Part A: real orbit pol_k16: exact exterior-harmonic pi vs the Lemma-138-P bound, and vs the old Neumann-edge (127-P) pi at R = 100.
Part B: operator Pi_S(k) = nu*gam/rc' * Tr(k), Tr = sqrt(2 rho1 cA N_k / nu + rho1^2) (Lemma 127-T, 119's rho0/rho1, proxy sups),
        for layouts (R1, rc', rc, R2) given on the command line; edge term = 0 (booked in rho_R, 117-R/126).
usage: python3 s3r_press.py [rc'=37] [rc=50] [R2=100]   FLOAT, < 1 min."""
import sys, os, math, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'gal'))
a = [float(v) for v in sys.argv[1:]]
RCP = a[0] if len(a) > 0 else 37.0; RC = a[1] if len(a) > 1 else 50.0; R2 = a[2] if len(a) > 2 else 100.0
nu = 2/65
gam = math.sqrt(1 - (RCP/RC)**2)
print(f"layout: S1 = [{RCP}, {RC}], R2 = {R2};  gam = {gam:.4f};  nu*gam/rc' = {nu*gam/RCP:.4e}")
# ---------------- Part A (orbit)
import gal_checks as gch
x, meta = gch.load('/root/cyl/dnsval/pol_k16.npz')
be = gch.CoreBackend(gch.size_of(meta['size'])); x = be.validate(x); c, Om = be.unpack(x); K, M = be.K, be.M
b = be.basis; R = b.nodes[-1]; W1 = be.wall_omega(c); m = np.arange(-M, M + 1)
p0, p1, p2 = (np.einsum('kmj,j->km', c, b.eval(np.array([R]), d)[0]) for d in range(3))
WR = -(p2 + p1/R - m[None]**2*p0/R**2)
def ring_ext(w1, r1, r2):      # exterior-harmonic pi (DtN edge): b_m = nu i m w_m/(-mu) ... |b| = nu|w_m|
    e = 0.0
    for i, mm in enumerate(m):
        mu = abs(mm)
        if mu == 0: continue
        bb = nu*abs(w1[i]); e += 2*np.pi*mu*bb**2*(r1**(-2.0*mu) - r2**(-2.0*mu))
    return math.sqrt(e)
def ring_neu(w1, wR, r1, r2):  # 127-P Neumann-edge model (Dirichlet edge at R), for comparison
    e = 0.0
    for i, mm in enumerate(m):
        mu = abs(mm)
        if mu == 0: continue
        g1 = nu*1j*mm*w1[i]; gR = nu*1j*mm*wR[i]/R; eps = R**(-mu)
        Mx = np.array([[mu*eps, -mu], [mu/R, -mu*eps/R]], complex)
        A, bb = np.linalg.solve(Mx, np.array([g1, gR]))
        e += 2*np.pi*mu*(abs(A)**2*((r2/R)**(2*mu) - (r1/R)**(2*mu)) + abs(bb)**2*(r1**(-2.0*mu) - r2**(-2.0*mu)))
    return math.sqrt(e)
rings = [(RCP, RC), (40.0, 100.0)]
out = {'layout': [RCP, RC, R2], 'gam': gam, 'orbit': {}}
print("\nPart A: orbit pol_k16 (float).  pi_DtN = exterior-harmonic (138-P, exact under the DtN edge); pi_Neu = 127-P Neumann edge at R=100")
print(" k | ||om(1)|| | ring        pi_DtN     138-P bound  ratio | pi_Neu(full)  pi_Neu(wall)")
for kk in (0, 1, 2, 3, 4, 8, 16):
    w1 = W1[K + kk]; wR = WR[K + kk]; L2 = math.sqrt(2*np.pi*np.sum(abs(w1)**2))
    for (r1, r2) in rings:
        g = ring_ext(w1, r1, r2); gm = math.sqrt(1 - (r1/r2)**2)
        bd = nu*gm/r1*L2; gn = ring_neu(w1, wR, r1, r2); gw = ring_neu(w1, 0*wR, r1, r2)
        print(f"{kk:2d} | {L2:9.3e} | [{r1:4.0f},{r2:4.0f}] {g:.3e}  {bd:.3e}  {bd/max(g,1e-300):6.3f} | {gn:.3e}   {gw:.3e}")
        out['orbit'][f"{kk}_{r1:.0f}_{r2:.0f}"] = dict(L2=L2, pi_dtn=g, bound=bd, pi_neu=gn, pi_neu_wall=gw)
# sup |Ubar - e1| and |grad Ubar| at r = R (time-mean + all harmonics, over theta and tau): the wake-coefficient size seen beyond R2
th = np.linspace(0, 2*np.pi, 721, endpoint=False); tau = np.linspace(0, 2*np.pi, 64, endpoint=False)
import gal_bc
pb = [gal_bc.psi_base_radial(np.array([R]), d)[0] for d in range(3)]
PS = [np.einsum('kmj,j->km', c, b.eval(np.array([R]), d)[0]) for d in range(3)]
Et = np.exp(1j*np.outer(np.arange(-K, K+1), tau)); Eth = np.exp(1j*np.outer(m, th))
def grid(A): return np.real(Et.T @ A @ Eth)
ps_th = grid(PS[0]*1j*m[None]) + pb[0]*np.cos(th)[None]; ps_r = grid(PS[1]) + pb[1]*np.sin(th)[None]
ur = ps_th/R; ut = -ps_r
dev = np.hypot(ur - np.cos(th)[None], ut + np.sin(th)[None])
print(f"\nwake coefficient at r = R = {R:.0f}: sup_(tau,th) |u - e1| = {dev.max():.3f} (time-mean sup {dev.mean(0).max():.3f}); at theta = 0 mean {dev.mean(0)[0]:.3f}")
out['wake_dev_R'] = float(dev.max())
# ---------------- Part B (operator)
_src = open(os.path.join(HERE, 'hk_bound.py')).read().split('for (ell,gap,lab)')[0]
_ns = {}; exec(_src, _ns); rho, Om_, nu_, Cbar, Gbar = (_ns[k] for k in ('rho', 'Om', 'nu', 'Cbar', 'Gbar'))
print(f"\nPart B: Pi_S(k) = nu*gam/rc' * Tr (edge term 0 under the DtN edge);  S1 = [{RCP},{RC}], R2 = {R2}")
print("   k   | rho0     rho1     N_k   | Tr(cA=5.693) | Pi_S(DtN)  | 127 formulas at this layout: Pi_wall   Pi_edge(Dirichlet R_D=R2)  sum")
out['PiS'] = {}
for k in (120, 200, 400, 1000, 1e4):
    best = None
    for i in range(1, 4000):
        s = i*0.01; rr = rho(k, s)
        if rr is None: continue
        r0, r1 = rr; N = 1 + k*Om_*r0 + Cbar*r1 + Gbar*r0; T5 = math.sqrt(2*r1*5.693*N/nu_ + r1*r1)
        if best is None or T5 < best[-1]: best = (r0, r1, N, T5)
    r0, r1, N, T5 = best
    Pi = nu*gam/RCP*T5
    Pw127 = nu*1.0001/RCP*T5; Pe127 = nu*(RC/R2)/math.sqrt(R2 - 1)*T5
    print(f"{k:>7} | {r0:.2e} {r1:.2e} {N:6.2f} | {T5:8.2f}   | {Pi:.3e}  | {Pw127:.3e}  {Pe127:.3e}  {Pw127+Pe127:.3e}")
    out['PiS'][str(k)] = dict(rho0=r0, rho1=r1, N=N, Tr=T5, PiS=Pi, Pw127=Pw127, Pe127=Pe127)
json.dump(out, open(f's3r_press_{RCP:.0f}_{RC:.0f}_{R2:.0f}.json', 'w'), indent=1, default=float)
