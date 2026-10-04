"""a390 time-stepper, milestone 1 (dense CPU prototype, small sizes only).
Semi-discrete system (milestone 0, verified to 1e-13 on interior rows):   B a' + G(a) = 0 on interior rows,
boundary (trace) rows algebraic:  G_bnd(a(t)) + mu(t) = 0,  mu(t) = sum_k mis_k e^{ik Om t},  mis_k = [R^HB_k - Om D_k - FFT_t G]_bnd
evaluated on the previous period's harmonics (periodic boundary relaxation): at a periodic fixed point the HB equations hold exactly.
IMEX SBDF2: linear part L = dG/da at a = 0 (base flow + viscous + boundary rows) implicit, N(a) = G(a) - L a explicit.
usage: GAL_R=100 GAL_BC_M0=DTN python3 ts1_proto.py REF_HB.npz SPEC [dt] [periods] [perturb]"""
import os, sys, time, numpy as np, scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(os.path.dirname(HERE), 'gal')]
import gal_core as gc, gal_jac as J, gal_newton as gn
gn.set_re(float(os.environ.get('GAL_RE', '65'))); t00 = time.time()
say = lambda m: print(f"[ts1 {time.time()-t00:6.1f}s] {m}", flush=True)
ref, S = sys.argv[1], sys.argv[2]
dt = float(sys.argv[3]) if len(sys.argv) > 3 else 0.02; NP = int(sys.argv[4]) if len(sys.argv) > 4 else 40
eps = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-2
xr = gn.load_checkpoint(ref)[0]; C = gc._core_for(S); cr, Omr = gc.unpack_x(xr, S); K, M, n = C.K, C.M, C.n; nm = 2*M + 1
p = S.split(','); p[3] = '0'; C0 = gc._core_for(','.join(p)); p[3] = '1'; C1 = gc._core_for(','.join(p))
NN = nm*n; bnd = np.zeros((nm, n), bool); bnd[:, np.asarray(C.basis.trace_idx)] = True; bf = bnd.ravel()
G = lambda a, Om: C0.residual(a.reshape(1, nm, n), Om)[0].ravel()

# dense operators (prototype): L = dG/da at 0, B = mass (interior rows), via unit probes
cache = f"/tmp/ts1_ops_{S.replace(',', '_')}.npz"
if os.path.exists(cache):
    z_ = np.load(cache); L, Bm = z_['L'], z_['B']
else:
  say(f"probing {NN} columns (K={K}, M={M}, n={n})")
  L = np.zeros((NN, NN), complex); Bm = np.zeros((NN, NN), complex); z0 = np.zeros((1, nm, n), complex); z1 = np.zeros((3, nm, n), complex)
  for i in range(NN):
    e = np.zeros(NN, complex); e[i] = 1
    L[:, i] = J.jac_array(C0, z0, Omr, e.reshape(1, nm, n), real=False)[0].ravel()
    cc = z1.copy(); cc[2] = e.reshape(nm, n)
    Bm[:, i] = (J._domega(C1, cc, real=False, Om=Omr)[2] / 1j).ravel()
  np.savez(cache, L=L, B=Bm)
if os.environ.get("TS_ALG_BND") == "1": Bm[bf, :] = 0     # default: keep the boundary rows' own d/dOm part as their mass
dbg = lambda nm_, v: say(f"  {nm_}: finite {np.isfinite(v).all()}  max {np.nanmax(np.abs(v)):.2e}")
dbg('L', L); dbg('B', Bm)
say("operators built")

def harmonics(hist, Om, tt):                       # c_k from the last full period of samples (trapezoid, periodic)
    T = 2*np.pi/Om; sel = tt >= tt[-1] - T - 1e-12; ts, H = tt[sel], hist[sel]
    w = np.full(len(ts), dt); w[0] = w[-1] = dt/2; w *= T/w.sum()
    return np.array([(w[:, None]*H*np.exp(-1j*k*Om*(ts - ts[-1]))[:, None]).sum(0)/T for k in range(-K, K + 1)])

def mismatch(c, Om):                               # boundary-row correction (milestone 0)
    Rh = C.residual(c.reshape(2*K + 1, nm, n), Om); D = J._domega(C, c.reshape(2*K + 1, nm, n), Om=Om)
    Nt = 4*K + 4; t = 2*np.pi*np.arange(Nt)/Nt; E = np.exp(1j*np.outer(t, np.arange(-K, K + 1)))
    Gt = np.array([G(np.tensordot(E[a], c.reshape(2*K + 1, nm, n), axes=(0, 0)), Om) for a in range(Nt)])
    Gk = np.tensordot(np.conj(E).T/Nt, Gt, axes=(1, 0))
    mis = (Rh.reshape(2*K + 1, NN) - Om*D.reshape(2*K + 1, NN) - Gk); mis[:, ~bf] = 0
    return mis

A = 1.5*Bm/dt + L; lu = sla.lu_factor(A); dbg("A", A); dbg("LU", lu[0])
c = cr.reshape(2*K + 1, NN).copy(); Om = Omr
a = (np.exp(1j*0)*c).sum(0); a *= (1 + eps)                      # start on (a scaled copy of) the orbit at t = 0
mis = mismatch(c, Om); kk = np.arange(-K, K + 1)
mu = lambda t: (mis*np.exp(1j*kk*Om*t)[:, None]).sum(0)
Na = lambda a: G(a, Om) - L @ a
a_prev, N_prev = a.copy(), Na(a); t = 0.0
dbg('a0', a); dbg('G(a0)', G(a, Om)); dbg('N(a0)', N_prev); dbg('mis', mis)
r0 = (1.5*Bm/dt) @ a - N_prev - mu(dt); dbg("rhs0", r0); a = sla.lu_solve(lu, r0)           # first step (BDF1-like start; fine for a prototype)
t = dt; hist, tt = [a_prev, a], [0.0, dt]
steps_per = int(round(2*np.pi/Om/dt))
for per in range(NP):
    for s in range(steps_per):
        Nn = Na(a)
        rhs = Bm @ (2*a - 0.5*a_prev)/dt - (2*Nn - N_prev) - mu(t + dt)
        a_new = sla.lu_solve(lu, rhs); a_prev, a, N_prev = a, a_new, Nn; t += dt
        hist.append(a); tt.append(t)
        if per == 0 and (s < 12 or s % 50 == 0): say(f"   step {s}: |a| {np.abs(a).max():.3e}")
    H = np.array(hist[-2*steps_per:]); T_ = np.array(tt[-2*steps_per:])
    cn = harmonics(H, Om, T_)
    # phase-align to the reference (time shift) and compare
    ph = np.angle(np.vdot(cr[K + 1].ravel(), cn[K + 1])); sh = np.exp(-1j*kk*ph)[:, None]
    d = np.abs(cn*sh - cr.reshape(2*K + 1, NN)).max()/np.abs(cr).max()
    mis = mismatch(cn, Om)                                           # periodic boundary relaxation
    hist, tt = hist[-2*steps_per:], tt[-2*steps_per:]
    if per % 5 == 4 or per < 3: say(f"period {per+1}: max |c - c_ref|/max|c_ref| = {d:.2e}")
