"""412 S2: time-periodic W exterior on [x0, inf): k = 0 (S1 similarity form, w_s1c) + street harmonics k = 1..KW,
phase-factored omega_k = a_k exp(i k Phi(x)), Phi' = -Omega/U_c(x), psi_k eliminated by per-k Poisson solves.
Coupling: alternate (i) street solve given the mean (linear part exact, triads by fixed point), (ii) mean solve with
the street's own Reynolds term. Inflow (x0) and Omega from the orbit; nothing else from the orbit.
env: NS NE EM LMAP KW XK (street zeroed for x > XK), ORB/SIZE/GAL_R (orbit), OUTER (alternations)."""
import os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s1.py')}
exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
cheb, sample_chunked, nu, Om, KO = g['cheb'], g['sample_chunked'], g['nu'], g['Om'], g['K']
X0 = float(os.environ.get('X0', 100)); NS, NE = int(os.environ.get('NS', 48)), int(os.environ.get('NE', 32))
EM, L = float(os.environ.get('EM', 8)), float(os.environ.get('LMAP', 0.5))
KW = int(os.environ.get('KW', 3)); XK = float(os.environ.get('XK', 3000)); OUTER = int(os.environ.get('OUTER', 8))
UC0 = float(os.environ.get('UC0', 0.0245))

Dt, t = cheb(NS); t = -t; Dt = -Dt
De, te = cheb(NE); eta = te * EM; De = De / EM
n = (NS + 1) * (NE + 1)
TT, EE = np.meshgrid(t, eta, indexing='ij'); tf, ef = TT.ravel(), EE.ravel()
fin = tf < 1 - 1e-12
sf = np.where(fin, L * (1 + tf) / np.where(fin, 1 - tf, 1), 0.0)
xf = np.where(fin, X0 * np.exp(np.minimum(sf, 700)), np.inf)
ix = np.where(fin, 1 / np.where(fin, xf, 1), 0.0)
eps = np.where(fin, 1 / np.sqrt(nu * np.where(fin, xf, 1)), 0.0)
DT = np.kron(Dt, np.eye(NE + 1)); DE = np.kron(np.eye(NS + 1), De)
dtds = np.kron((1 - t) ** 2 / (2 * L), np.ones(NE + 1))
DS = dtds[:, None] * DT
A = DS - (ef / 2)[:, None] * DE; B = DE; Id = np.eye(n); B2 = B @ B; AmI = A - Id
Dx = ix[:, None] * A; Dy = eps[:, None] * B            # physical derivatives (0 rows at infinity)
inflow = tf == -1; lat = (np.abs(ef) == EM) & ~inflow; inf_ = (~fin) & ~(np.abs(ef) == EM)
latm = np.where(lat & (ef < 0))[0]; latp = latm - NE
street = fin & (xf <= XK)                               # street unknowns live here
yv = np.where(fin, ef * np.sqrt(nu * np.where(fin, xf, 1)), 0.0)

# phase: Phi(x) = int_x0^x -Om/Uc, Uc = 1 - UC0 sqrt(130/x)
xx = np.where(street, xf, X0)
kap = -Om / (1 - UC0 * np.sqrt(130.0 / xx))
from scipy.integrate import quad
Phi = np.array([quad(lambda z: -Om / (1 - UC0 * np.sqrt(130.0 / z)), X0, x)[0] if s_ else 0.0 for x, s_ in zip(xx, street)])

# inflow data from orbit
Fi = sample_chunked(xf[inflow], yv[inflow])
phi_in = np.real(Fi[0][0]) - yv[inflow]; W_in = X0 * np.real(Fi[0][1])
a_in = {k: Fi[k][1] for k in range(1, KW + 1)}; p_in = {k: Fi[k][0] for k in range(1, KW + 1)}   # Phi(x0)=0

# ---------------- k = 0 solver (w_s1c form) ----------------
x2 = np.where(fin, np.where(fin, xf, 0) ** 2, 0.0)
NX = nu * ix
def solve_mean(Src, phi, Wv):
    rhs = np.where(Src != 0, x2 * Src, 0.0)
    for it in range(30):
        Bp, Ap, BW, AW = B @ phi, A @ phi, B @ Wv, AmI @ Wv
        R1 = B2 @ phi + NX * (AmI @ Ap) + nu * Wv
        R2 = (1 + eps * Bp) * AW - eps * Ap * BW - B2 @ Wv - NX * ((A - 2 * Id) @ AW) - rhs
        J11 = B2 + NX[:, None] * (AmI @ A); J12 = nu * Id
        J21 = (eps * AW)[:, None] * B - (eps * BW)[:, None] * A
        J22 = (1 + eps * Bp)[:, None] * AmI - (eps * Ap)[:, None] * B - B2 - NX[:, None] * ((A - 2 * Id) @ AmI)
        for R, Ja, Jb, w in ((R1, J11, J12, 0), (R2, J21, J22, 1)):
            for m in (inflow, lat, inf_): Ja[m] = 0; Jb[m] = 0
            if w == 0:
                R[inflow] = phi[inflow] - phi_in; Ja[inflow, inflow] = 1
                R[lat] = (B @ phi)[lat]; Ja[lat] = B[lat]
                R[latm] = phi[latm] + phi[latp]; Ja[latm] = 0; Ja[latm, latm] = 1; Ja[latm, latp] = 1
                R[inf_] = (DT @ phi)[inf_]; Ja[inf_] = DT[inf_]
            else:
                R[inflow] = Wv[inflow] - W_in; Jb[inflow, inflow] = 1
                R[lat] = Wv[lat]; Jb[lat, lat] = 1
                R[inf_] = (DT @ Wv)[inf_]; Jb[inf_] = DT[inf_]
        J = np.block([[J11, J12], [J21, J22]]); R = np.r_[R1, R2]
        sc = 1 / np.abs(J).max(1); d = np.linalg.solve(J * sc[:, None], -R * sc)
        phi = phi + d[:n]; Wv = Wv + d[n:]
        if abs(d).max() < 1e-11: break
    return phi, Wv, it

# ---------------- street operators ----------------
Dxk = {k: Dx + 1j * k * kap[:, None] * Id * street[:, None] for k in range(-KW, KW + 1)}
Dxk = {k: (Dx + 1j * k * np.diag(np.where(street, kap, 0.0))) for k in range(-KW, KW + 1)}
Dyy = Dy @ Dy
Lk = {k: Dxk[k] @ Dxk[k] + Dyy for k in range(1, KW + 1)}
off = ~street | inflow | lat                              # Dirichlet rows for a_k and psi_k (lat psi: Robin below)
Minv, gbc = {}, {}
for k in range(1, KW + 1):
    M = Lk[k].copy(); rows_d = ~street | inflow
    M[rows_d] = 0; M[rows_d, rows_d] = 1
    # lateral Robin: d_y psi = -/+ |k kap| psi  (decaying potential field)
    for sgn, msk in ((1, lat & (ef > 0) & street), (-1, lat & (ef < 0) & street)):
        M[msk] = Dy[msk] + (sgn * abs(k) * np.abs(kap[msk]))[:, None] * Id[msk]
    Minv[k] = np.linalg.inv(M)
    gb = np.zeros(n, complex); gb[inflow] = p_in[k]; gbc[k] = gb
interior_k = street & ~inflow & ~lat
def psi_of(k, a):
    r = np.where(interior_k, -a, 0.0) + gbc[k]
    return Minv[k] @ r
# linear street matrix (given mean) and its factorisation
def street_lin(u0, v0, w0x, w0y):
    Ak = {}
    for k in range(1, KW + 1):
        P = Minv[k] * np.where(interior_k, -1.0, 0.0)[None, :]      # d psi / d a
        uk = Dy @ P; vk = -(Dxk[k] @ P)
        Mk = 1j * k * Om * Id + u0[:, None] * Dxk[k] + v0[:, None] * Dy + w0x[:, None] * uk + w0y[:, None] * vk - nu * Lk[k]
        Mk[~interior_k] = 0; Mk[~interior_k, ~interior_k] = 1
        Ak[k] = Mk
    return Ak
def fields_k(a):
    out = {}
    for k in range(1, KW + 1):
        ps = psi_of(k, a[k]); out[k] = (a[k], Dy @ ps, -(Dxk[k] @ ps), Dxk[k] @ a[k], Dy @ a[k])
    for k in range(1, KW + 1):
        aa, u, v, ax, ay = out[k]
        out[-k] = (np.conj(aa), np.conj(u), np.conj(v), np.conj(ax), np.conj(ay))
    return out
def triads(fk):
    T = {}
    for k in range(1, KW + 1):
        s = np.zeros(n, complex)
        for j in range(-KW, KW + 1):
            l = k - j
            if j == 0 or l == 0 or abs(l) > KW: continue
            s += fk[j][1] * fk[l][3] + fk[j][2] * fk[l][4]
        T[k] = s
    return T
def reynolds(fk):   # -<u'.grad omega'> = -2 Re sum_k conj(u_k) d_x omega_k + conj(v_k) d_y omega_k
    return -2 * np.real(sum(np.conj(fk[k][1]) * fk[k][3] + np.conj(fk[k][2]) * fk[k][4] for k in range(1, KW + 1)))

# ---------------- alternation ----------------
phi = np.tile(phi_in, NS + 1); Wv = np.tile(W_in, NS + 1)
Src = np.zeros(n)
a = {k: np.zeros(n, complex) for k in range(1, KW + 1)}
for k in a: a[k][inflow] = a_in[k]
hist = []
for outer in range(OUTER):
    phi, Wv, itm = solve_mean(Src, phi, Wv)
    om0 = ix * Wv; u0 = 1 + eps * (B @ phi); v0 = -(Dx @ phi)
    w0x, w0y = Dx @ om0, Dy @ om0
    Ak = street_lin(u0, v0, w0x, w0y)
    lu = {k: np.linalg.inv(Ak[k]) for k in Ak}      # dense inverse once per mean
    for pic in range(60):
        fk = fields_k(a); T = triads(fk); dmax = 0
        for k in range(1, KW + 1):
            rhs = np.where(interior_k, -T[k], 0.0); rhs[inflow] = a_in[k]
            new = lu[k] @ rhs; dmax = max(dmax, abs(new - a[k]).max()); a[k] = new
        if dmax < 1e-11: break
    fk = fields_k(a); Snew = reynolds(fk)
    dS = abs(Snew - Src).max(); Src = Snew
    hist.append(dS)
    print('outer %d: mean Newton its %d, street picard its %d (last d %.1e), |dSrc| %.3e' % (outer, itm, pic, dmax, dS), flush=True)
    if dS < 1e-10: break
# ---------------- diagnostics ----------------
def at(field, xt, et):
    tt = (np.log(xt / X0) - L) / (np.log(xt / X0) + L)
    F = field.reshape(NS + 1, NE + 1)
    w = np.r_[0.5, np.ones(NS - 1), 0.5] * (-1) ** np.arange(NS + 1); d = tt - t
    col = (w / d) @ F / np.sum(w / d) if np.all(abs(d) > 1e-14) else F[np.argmin(abs(d))]
    w2 = np.r_[0.5, np.ones(NE - 1), 0.5] * (-1) ** np.arange(NE + 1); d2 = et - eta
    return np.sum(w2 * col / d2) / np.sum(w2 / d2)
for xt in [110, 130, 150, 200, 300, 500]:
    eph = np.exp(1j * quad(lambda z: -Om / (1 - UC0 * np.sqrt(130.0 / z)), X0, xt)[0])
    w1 = at(a[1], xt, 1.0 / np.sqrt(nu * xt)) * eph
    w2 = at(a[2], xt, 1.0 / np.sqrt(nu * xt)) * eph ** 2 if KW >= 2 else 0
    print('PROBE x=%4d y=1: om1=%+.6e%+.6ej |om1|=%.6e |om2|=%.3e  x*om0(eta=1)=%.6e' % (xt, w1.real, w1.imag, abs(w1), abs(w2), at(Wv, xt, 1.0)))
# orbit comparison (x <= 140, orbit R180)
xs = np.array([110., 120., 130., 140.]); o = g['sample'](xs, np.ones(4))
for i, xt in enumerate(xs):
    eph = np.exp(1j * quad(lambda z: -Om / (1 - UC0 * np.sqrt(130.0 / z)), X0, xt)[0])
    w1 = at(a[1], xt, 1.0 / np.sqrt(nu * xt)) * eph
    print('ORB x=%d y=1: |om1| W %.4e orbit %.4e  rel diff %.3e ; om0 W %.4e orbit %.4e' % (xt, abs(w1), abs(o[1][1][i]), abs(w1 - o[1][1][i]) / abs(o[1][1][i]),
          at(Wv, xt, 1.0 / np.sqrt(nu * xt)) / xt, o[0][1][i].real))
print('deficit at inf %.6f' % (phi.reshape(NS + 1, NE + 1)[-1, -1] - phi.reshape(NS + 1, NE + 1)[-1, 0]))
