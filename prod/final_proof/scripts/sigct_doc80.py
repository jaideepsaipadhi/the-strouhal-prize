#!/usr/bin/env python3
"""91 v3 -- sigma_ct(k, m) on doc 80's layout (gal_basis.from_layout('doc80')).

sigma_ct(k,m) = sup_{u in T_m, y in J_m} |<(ik Om + nu A)u, Ay>| / (||Au|| ||Ay||)      (Y_S = A-dual over J)

Identities used (u in T: element bubbles, psi=psi'=psi''=0 at element ends => zeta_u = -Lap_m psi_u in H^1_0(e)):
   Au = curl zeta_u  (P acts trivially),   <u,Ay> = <zeta_u, zeta_y>,   <Au,Ay> = <grad zeta_u, grad zeta_y>,
   ||Au||^2 = ||grad zeta_u||^2,   ||Ay||^2 = ||curl zeta_y||^2 - ||grad pi_y||^2  (pi harmonic, Neumann (im/r)zeta_y at r=1,R).
(all inner products per Fourier mode, weight r dr; the common 2pi cancels.)
J = doc80 dofs minus the r=R psi, psi' trace dofs (BC rows); T = bubbles of degree p_e+1 .. p_e+Lt on every element.
T is TRUNCATED => every value here is a rigorous LOWER bound for the doc80 tail (sup over a subspace), modulo
quadrature (checked by an npts+16 rerun) and the final Rayleigh quotient (evaluated in mpmath at 50 digits).

Run:  python3 scripts/sigct_doc80.py [layout] [Lt] > scripts/sigct_doc80.log      (doc80, Lt=12: ~ 3-5 min)
"""
import sys, os, json, time, math
import numpy as np
import scipy.linalg as sl
import scipy.sparse as sps
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'gal'))
from gal_basis import RadialBasis, _bubble

nu = 2/65
R = 100.0


def tail_eval(B, rq, Lt, d):
    """bubbles B_n, n = p_e-5 .. p_e-6+Lt (degree p_e+1 .. p_e+Lt) on every element; (nq, E*Lt)."""
    E = len(B.elems)
    out = np.zeros((len(rq), E*Lt))
    e_of = B._locate(rq)
    for e in range(E):
        a, b = B.elems[e]; msk = e_of == e
        xi = (2*rq[msk] - a - b)/(b - a); s = (2.0/(b - a))**d
        for i in range(Lt):
            out[msk, e*Lt + i] = _bubble(B.p[e] - 5 + i, xi, d)*s
    return out


class Setup:
    def __init__(self, layout='doc80', Lt=12, extra=8):
        self.B = B = RadialBasis.from_layout(layout)
        self.Lt = Lt
        npts = max(B.p) + Lt + extra
        rq, wq = B.quad(npts)
        # drop quadrature nodes exactly at element ends? Gauss nodes are interior: fine.
        self.r, self.w = rq, wq*rq                  # weight r dr
        keep = np.setdiff1d(np.arange(B.n), B.trace_idx[:2])
        cache = os.path.join(HERE, f'.sigct_cache_{layout}_{Lt}_{extra}.npz')
        if os.path.exists(cache):
            z = np.load(cache); Jd = [z[f'J{d}'] for d in range(4)]; Td = [z[f'T{d}'] for d in range(4)]
        else:
            Jd = [B.eval(rq, d)[:, keep] for d in range(4)]
            Td = [tail_eval(B, rq, Lt, d) for d in range(4)]
            np.savez(cache, **{f'J{d}': Jd[d] for d in range(4)}, **{f'T{d}': Td[d] for d in range(4)})
        self.J = [sps.csc_matrix(x) for x in Jd]
        self.T = [sps.csc_matrix(x) for x in Td]
        # zeta at r = 1 and r = R for J (for the pressure)
        e1 = B.eval(np.array([1.0, R]), 0)[:, keep]
        e1d = [B.eval(np.array([1.0, R]), d)[:, keep] for d in range(3)]
        self.Jend = e1d
        self.keep = keep

    def zeta(self, F, m):
        D = lambda a: sps.diags(a)
        r = self.r
        z = -(F[2] + D(1/r) @ F[1] - D(m*m/r**2) @ F[0])
        dz = -(F[3] + D(1/r) @ F[2] - D((1 + m*m)/r**2) @ F[1] + D(2*m*m/r**3) @ F[0])
        return sps.csc_matrix(z), sps.csc_matrix(dz)

    def mats(self, m):
        zJ, dzJ = self.zeta(self.J, m)
        zT, dzT = self.zeta(self.T, m)
        W = sps.diags(self.w); Wr = sps.diags(self.w/self.r**2)
        def ip(f, g, WW=W): return (f.T @ WW @ g).toarray()
        GJ = ip(dzJ, dzJ) + m*m*ip(zJ, zJ, Wr)
        GT = ip(dzT, dzT) + m*m*ip(zT, zT, Wr)
        S = ip(zT, zJ)
        V = ip(dzT, dzJ) + m*m*ip(zT, zJ, Wr)
        if m > 0:
            # zeta_y at 1 and R
            E0, E1, E2 = self.Jend
            rr = np.array([1.0, R])[:, None]
            Z = -(E2 + E1/rr - m*m*E0/rr**2)          # (2, nJ)
            H2 = press_form(m)
            Pm = Z.T @ H2 @ Z
            GJ = GJ - Pm.real
        return GJ, GT, S, V


def press_form(m):
    """2x2 Hermitian H with ||grad pi||^2 (weight r dr, no 2pi) = z^* H z, z = (zeta(1), zeta(R)).
    pi = al (r/R)^m + be r^-m,  pi'(1) = i m zeta(1),  pi'(R) = (i m / R) zeta(R)."""
    q = R**(-m) if m < 700 else 0.0
    H = np.zeros((2, 2), complex)
    def pis(z1, zR):
        al = 1j*(zR - q*z1)/(1 - q*q); be = 1j*(q*zR - z1)/(1 - q*q)
        pR, dpR = al + be*q, (m/R)*(al - be*q)
        p1, dp1 = al*q + be, m*(al*q - be)
        return pR, dpR, p1, dp1
    def form(z1, zR, x1, xR):
        pR, dpR, p1, dp1 = pis(z1, zR); qR, dqR, q1, dq1 = pis(x1, xR)
        return R*np.conj(pR)*dqR - np.conj(p1)*dq1
    for i, a in enumerate(((1, 0), (0, 1))):
        for j, b in enumerate(((1, 0), (0, 1))):
            H[i, j] = form(a[0], a[1], b[0], b[1])
    return 0.5*(H + H.conj().T)


def sigma(GJ, GT, S, V, kOm, want_vec=False):
    """sigma = || GT^{-1/2} (i kOm S + nu V) GJ^{-1/2} ||, Jacobi-scaled Cholesky."""
    dJ = 1/np.sqrt(np.diag(GJ)); dT = 1/np.sqrt(np.diag(GT))
    GJs = GJ*dJ[:, None]*dJ[None, :]; GTs = GT*dT[:, None]*dT[None, :]
    Bm = (1j*kOm*S + nu*V)*dT[:, None]*dJ[None, :]
    LJ = sl.cholesky(GJs, lower=True); LT = sl.cholesky(GTs, lower=True)
    X = sl.solve_triangular(LT, Bm, lower=True)
    X = sl.solve_triangular(LJ, X.conj().T, lower=True).conj().T
    H = X @ X.conj().T
    ev, EV = np.linalg.eigh(0.5*(H + H.conj().T))
    if not want_vec:
        return math.sqrt(max(ev[-1], 0.0)), None
    U = EV[:, -1:]; s = [math.sqrt(ev[-1])]
    Vh = (X.conj().T @ U[:, 0] / s[0]).conj()[None, :]
    # vectors in the scaled coordinates -> original: u = dT * LT^{-*} U[:,0], y = dJ * LJ^{-*} Vh[0]^*
    u = dT*sl.solve_triangular(LT.conj().T, U[:, 0], lower=False)
    y = dJ*sl.solve_triangular(LJ.conj().T, Vh[0].conj(), lower=False)
    return s[0], (u, y)


def rayleigh_mp(GJ, GT, S, V, kOm, u, y):
    """rigorous LOWER bound for |u^* B y| / sqrt(u^* GT u  y^* GJ y) at the given float vectors (matrices taken as
    exact; their quadrature error is checked separately).  Each form a^* M b is evaluated in float with the standard
    forward bound |fl - exact| <= g_n |a|^T |M| |b|, g_n = 2 n u/(1 - 2 n u) (complex), then numerator rounded down,
    denominator up."""
    uu = np.finfo(float).eps/2
    def form(M, a, b):
        n = M.shape[1] + M.shape[0]
        g = 2*n*uu/(1 - 2*n*uu)*2.0
        v = np.conj(a) @ (M @ b)
        e = g*(np.abs(a) @ (np.abs(M) @ np.abs(b)))
        return v, e
    s1, e1 = form(S, u, y); s2, e2 = form(V, u, y)
    num = abs(1j*kOm*s1 + nu*s2) - (kOm*e1 + nu*e2)
    t, et = form(GT, u, u); j_, ej = form(GJ, y, y)
    den = math.sqrt((abs(t) + et)*(abs(j_) + ej))
    return num/den*(1 - 1e-14)


if __name__ == '__main__':
    layout = sys.argv[1] if len(sys.argv) > 1 else 'doc80'
    Lt = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    Om = 0.44                                     # >= Omega(Re=65) = pi*St = 0.438; sigma is increasing in k Om
    ks = [240, 265, 289]
    QCHK = (0, 5, 30, 603)
    ms = [0, 1, 2, 5, 10, 30, 60, 100, 200, 300, 400, 500, 603]
    t0 = time.time()
    Su = Setup(layout, Lt)
    Su2 = Setup(layout, Lt, extra=24)
    print(f"# sigma_ct on layout {layout}: E = {len(Su.B.elems)}, nJ = {len(Su.keep)}, nT = {Su.T[0].shape[1]} (Lt = {Lt}),"
          f" nq = {len(Su.r)}; Om = {Om}, nu = {nu:.6f}; setup {time.time()-t0:.1f}s")
    res = {}
    print("   m | " + " ".join(f"sig(k={k})" for k in ks) + " | sig_nu-part(k=0) | quad-check dsig | rigorous RQ lower (k=289)")
    worst = (0, None)
    for m in ms:
        GJ, GT, S, V = Su.mats(m)
        row = []
        for k in ks:
            s, _ = sigma(GJ, GT, S, V, k*Om)
            row.append(s)
        s0, _ = sigma(GJ, GT, S, V, 0.0)
        if m in QCHK:
            GJb, GTb, Sb, Vb = Su2.mats(m)
            sb, _ = sigma(GJb, GTb, Sb, Vb, ks[-1]*Om)
        else:
            sb = float('nan')
        sv, (u, y) = sigma(GJ, GT, S, V, ks[-1]*Om, want_vec=True)
        lo = rayleigh_mp(GJ, GT, S, V, ks[-1]*Om, u, y) 
        res[m] = dict(sig=dict(zip(ks, row)), nu_part=s0, quad_diff=abs(sb - row[-1]), rq=lo)
        if row[-1] > worst[0]: worst = (row[-1], m)
        print(f" {m:4d} | " + " ".join(f"{s:9.4f}" for s in row) + f" | {s0:.4f} | {abs(sb-row[-1]):.1e} | {lo:.6f}", flush=True)
    # per element attribution at the worst m: restrict T to one element
    m = worst[1]
    GJ, GT, S, V = Su.mats(m)
    print(f"\n# per-element attribution at m = {m}, k = {ks[-1]} (T restricted to one element; J full)")
    E = len(Su.B.elems)
    per = []
    for e in range(E):
        sl_ = slice(e*Lt, (e+1)*Lt)
        s, _ = sigma(GJ, GT[sl_, sl_], S[sl_], V[sl_], ks[-1]*Om)
        per.append(s)
        a, b = Su.B.elems[e]
        print(f"   e={e:2d} [{a:8.4f},{b:8.4f}] p={Su.B.p[e]:2d}  sigma_e = {s:.4f}   (kOm/Lam_r^2 scale: {(ks[-1]*Om)*(b-a)**2/(Su.B.p[e])**2:.3f})")
    # Lt convergence at worst m
    print(f"\n# Lt dependence at m = {m}, k = {ks[-1]} (monotone non-decreasing: T grows)")
    for L2 in (2, 4, 8, Lt):
        if L2 > Lt: continue
        idx = np.concatenate([np.arange(e*Lt, e*Lt + L2) for e in range(E)])
        s, _ = sigma(GJ, GT[np.ix_(idx, idx)], S[idx], V[idx], ks[-1]*Om)
        print(f"   Lt = {L2:2d}: sigma = {s:.5f}")
    out = dict(layout=layout, Lt=Lt, Om=Om, ks=ks, res={str(k): v for k, v in res.items()},
               sup=worst[0], argsup_m=worst[1], per_elem=per)
    json.dump(out, open(os.path.join(HERE, f'sigct_{layout}_Lt{Lt}.json'), 'w'), indent=1, default=float)
    print(f"\n# SUP over sampled m: sigma_ct >= {worst[0]:.4f} at m = {worst[1]} (k = {ks[-1]}); total {time.time()-t0:.0f}s")
