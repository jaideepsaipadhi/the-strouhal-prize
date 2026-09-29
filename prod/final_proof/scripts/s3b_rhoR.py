"""s3b_rhoR.py -- 158: the inner-edge reflection rho_R' (138 §2.1) recomputed with the FULL k-COUPLED (Hill) linearisation
about pol_k16 and the 2-D border (phase + amplitude) removing the resonant directions.

Operator (FLOAT, IND): psi-omega, Fourier |m| <= Ms in theta, response harmonics |k| <= Kc in tau (one window, shared by all
incoming k), orbit harmonics |j| <= Jmax coupled exactly (Toeplitz in m, convolution in k), 2nd-order FD in r (graded grid as
s3r_rhoR), Thom wall, outer Rout: omega = 0, psi Laplace-DtN (same model edge as 138, for comparability).
   (L z)_k = i k Om w_k + sum_j [ U_j . grad w_{k-j} + u_{k-j} . grad Wbar_j ] - nu Lap w_k ,   -Lap psi_k = w_k
Scattering problem (138 §2.1, now Floquet): L u_sc = -(1-chi_w) B_w(t) u_in,  u_sc = -u_in at r = 1, with
   B_w(t) = ((U(t) - e1).grad) + (.grad) U(t)   (ALL orbit harmonics), u_in = exact Oseen-e1 family at harmonic k_in.
   The response lives in all harmonics k_in + j; rho_R' := ||u_sc||_{H1(S1) x L2(period)} / ||u_in||_{H1(S1)}.
Border (the neutral/resonant directions): the two eigenvalues of the pencil L v = mu M v (M = identity on interior omega
rows) nearest 0 are computed (mu_1 ~ 0 <-> d_tau xbar, mu_2 ~ -lambda_2 <-> amplitude/Landau mode, 137); reported with the
overlap of v_1 with the exact d_tau xbar of the orbit. Three inverses are applied to the same data:
   UNB  : L^{-1} f                                             (138's quantity, now coupled)
   SPEC : L^{-1} f - sum_j v_j (l_j^H f) / (mu_j l_j^H M v_j) (Riesz-deflated; l_j left eigenvectors)
   NK   : [[L, M V],[V^H W, 0]]^{-1} (f, 0)                    (NK-type border: columns M v_j, rows = omega-L2(r dr) orthogonality)
   PH   : as NK with the phase column only (1-D border, = gal_jac's border) -- to isolate the amplitude contribution.
Also: power-iteration estimate of ||inverse|| (omega rows -> omega L2(r dr)) for UNB / SPEC / NK.
usage: python3 s3b_rhoR.py [Ms=24] [hmax=0.3] [Rout=70] [Kc=2] [Jmax=2Kc]   env S3B_OM (override Omega), S3B_FAMS, S3B_KIN
FLOAT.  Output s3b_rhoR_M{Ms}_K{Kc}_J{J}[_om..].json"""
import sys, os, json, time, numpy as np
import scipy.linalg as sla
from scipy.special import kve
from scipy.sparse.linalg import LinearOperator, eigs
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import gal_checks as gch, gal_bc
a = [float(v) for v in sys.argv[1:]]
Ms = int(a[0]) if len(a) > 0 else 24
HMAX = a[1] if len(a) > 1 else 0.3
ROUT = a[2] if len(a) > 2 else 70.0
Kc = int(a[3]) if len(a) > 3 else 2
RCP, RC, RA, RB = 37.0, 50.0, 28.9, 34.7
NU = 2/65; KW = 1/(2*NU)
FAMS = os.environ.get('S3B_FAMS', 'U1,U2,S2,Wup').split(',')
KIN = [int(v) for v in os.environ.get('S3B_KIN', '0,1,2').split(',')]
x, meta = gch.load('/root/cyl/dnsval/pol_k16.npz')
be = gch.CoreBackend(gch.size_of(meta['size'])); x = be.validate(x); c, OM0 = be.unpack(x); b = be.basis; M0 = be.M; K0 = be.K
OM = float(os.environ.get('S3B_OM', OM0))
Jmax = int(a[4]) if len(a) > 4 else min(2*Kc, K0)
r = [1.0]; h = 0.01
while r[-1] < ROUT:
    r.append(min(r[-1] + h, ROUT)); h = min(h*1.06, HMAX)
r = np.array(r); N = len(r)
ms = np.arange(-Ms, Ms + 1); nm = len(ms); im = 1j*ms; mb = np.arange(-M0, M0 + 1)
ks = np.arange(-Kc, Kc + 1); nk = len(ks); n2 = 2*nm; nb = nk*n2
def PS(kk): return slice(kk*n2, kk*n2 + nm)
def OS(kk): return slice(kk*n2 + nm, (kk + 1)*n2)
# ---- orbit harmonics j: mode arrays (N, 2M0+1) of U_r, U_th, dW/dr, dW/dth ; W = -Lap psi
bev = [b.eval(r, d).T for d in range(4)]
base = gal_bc.base_modes(r)
FLD = {}
for j in range(-Jmax, Jmax + 1):
    PB = np.array([c[K0 + j] @ bev[d] for d in range(4)])       # (4, 2M0+1, N)
    if j == 0:
        for m_, g in base.items(): PB[:, M0 + m_] += g
    lap = PB[2] + PB[1]/r - mb[:, None]**2*PB[0]/r**2
    dlap = PB[3] + PB[2]/r - PB[1]/r**2 - mb[:, None]**2*(PB[1]/r**2 - 2*PB[0]/r**3)
    FLD[j] = dict(Ur=(1j*mb[:, None]*PB[0]/r).T, Ut=(-PB[1]).T, Wr=(-dlap).T, Wth=(-1j*mb[:, None]*lap).T,
                  psi=PB[0].T, om=(-lap).T)
e1 = dict(Ur=np.zeros(2*M0 + 1, complex), Ut=np.zeros(2*M0 + 1, complex))
e1['Ur'][M0 + 1] = e1['Ur'][M0 - 1] = 0.5; e1['Ut'][M0 + 1] = 0.5j; e1['Ut'][M0 - 1] = -0.5j
TI = M0 + (ms[:, None] - ms[None, :]); TMASK = np.abs(ms[:, None] - ms[None, :]) <= M0; TI = np.where(TMASK, TI, 0)
def toep(v):   # v (2M0+1,) modes -> (nm, nm) T[m, m'] = v_{m - m'}
    return np.where(TMASK, v[TI], 0)
chi = np.clip((r - RA)/(RB - RA), 0, 1); chi = chi*chi*(3 - 2*chi)
hm = np.r_[np.nan, np.diff(r)]; hp = np.r_[np.diff(r), np.nan]
def fdw(i):
    a_, b_ = hm[i], hp[i]
    d1 = np.array([-b_/(a_*(a_+b_)), (b_-a_)/(a_*b_), a_/(b_*(a_+b_))])
    d2 = np.array([2/(a_*(a_+b_)), -2/(a_*b_), 2/(b_*(a_+b_))])
    return d1, d2
I_nm = np.eye(nm)
def blocks(i, which=(0, 1, 2)):
    """(A_i, B_i, C_i) (nb x nb): row blocks of FD point i; which selects the needed ones."""
    out = {w: np.zeros((nb, nb), complex) for w in which}
    if i == 0:
        h0 = r[1] - r[0]
        for kk in range(nk):
            if 1 in out:
                Bm = out[1]; Bm[PS(kk), PS(kk)] = I_nm; Bm[OS(kk), OS(kk)] = I_nm
                Bm[OS(kk), PS(kk)] = -np.diag(2/h0**2 + ms**2)
            if 2 in out: out[2][OS(kk), PS(kk)] = 2/h0**2*I_nm
        return [out.get(w) for w in (0, 1, 2)]
    if i == N - 1:
        hN = r[-1] - r[-2]
        dg = np.where(ms == 0, 1.0, 1/hN + abs(ms)/r[-1]); og = np.where(ms == 0, 0.0, -1/hN)
        for kk in range(nk):
            if 1 in out: out[1][PS(kk), PS(kk)] = np.diag(dg); out[1][OS(kk), OS(kk)] = I_nm
            if 0 in out: out[0][PS(kk), PS(kk)] = np.diag(og)
        return [out.get(w) for w in (0, 1, 2)]
    d1, d2 = fdw(i); ri = r[i]; L = [d2[j] + d1[j]/ri for j in range(3)]
    T = {j: {q: toep(FLD[j][q][i]) for q in ('Ur', 'Ut', 'Wr', 'Wth')} for j in FLD}
    for w in out:
        Mx = out[w]
        for kk in range(nk):
            Mx[PS(kk), PS(kk)] = -L[w]*I_nm + (w == 1)*np.diag(ms**2/ri**2)
            if w == 1: Mx[PS(kk), OS(kk)] = -I_nm
            Mx[OS(kk), OS(kk)] = -NU*(L[w]*I_nm - (w == 1)*np.diag(ms**2/ri**2))
            if w == 1: Mx[OS(kk), OS(kk)] += 1j*ks[kk]*OM*I_nm
            for k2 in range(nk):
                j = ks[kk] - ks[k2]
                if abs(j) > Jmax: continue
                Tj = T[j]
                Mx[OS(kk), OS(k2)] += d1[w]*Tj['Ur']
                Mx[OS(kk), PS(k2)] += -d1[w]*Tj['Wth']/ri
                if w == 1:
                    Mx[OS(kk), OS(k2)] += Tj['Ut']*im[None, :]/ri
                    Mx[OS(kk), PS(k2)] += Tj['Wr']*im[None, :]/ri
    return [out.get(w) for w in (0, 1, 2)]

# ---- block LU  L = Lo U : Lo = (Bp_i diag, A_i sub), U = (I, G_i super)
t0 = time.time()
LU = [None]*N; G = [None]*N
for i in range(N):
    A_, B_, C_ = blocks(i)
    Bp = B_ if i == 0 else B_ - A_ @ G[i-1]
    LU[i] = sla.lu_factor(Bp, overwrite_a=True, check_finite=False)
    if i < N - 1: G[i] = sla.lu_solve(LU[i], C_, check_finite=False)
print(f"s3b_rhoR Ms={Ms} Kc={Kc} Jmax={Jmax} N_r={N} nb={nb} Rout={ROUT} Omega={OM:.8f} (orbit {OM0:.8f}); factor {time.time()-t0:.0f}s", flush=True)
Acache = {}
def Ablk(i):
    if i not in Acache: Acache[i] = blocks(i, (0,))[0]
    return Acache[i]
def solve(F):          # F (N, nb[, ncol])
    F = F.reshape(N, nb, -1); y = np.zeros_like(F)
    y[0] = sla.lu_solve(LU[0], F[0], check_finite=False)
    for i in range(1, N): y[i] = sla.lu_solve(LU[i], F[i] - Ablk(i) @ y[i-1], check_finite=False)
    for i in range(N - 2, -1, -1): y[i] = y[i] - G[i] @ y[i+1]
    return y
def solveH(F):         # L^H x = F
    F = F.reshape(N, nb, -1); y = F.copy()
    for i in range(N - 1): y[i+1] = y[i+1] - G[i].conj().T @ y[i]
    x_ = np.zeros_like(y); x_[N-1] = sla.lu_solve(LU[N-1], y[N-1], trans=2, check_finite=False)
    for i in range(N - 2, -1, -1):
        x_[i] = sla.lu_solve(LU[i], y[i] - Ablk(i+1).conj().T @ x_[i+1], trans=2, check_finite=False)
    return x_
# mass M (interior omega rows) and omega-L2(r dr) weights
Mmask = np.zeros((N, nb)); wt = np.zeros((N, nb))
dr = np.gradient(r)
for kk in range(nk):
    Mmask[1:N-1, OS(kk)] = 1; wt[:, OS(kk)] = (2*np.pi*r*dr)[:, None]
Mv = lambda z: Mmask[..., None]*z.reshape(N, nb, -1)
# ---- pencil eigenvalues nearest 0 (right and left)
t0 = time.time()
opR = LinearOperator((N*nb, N*nb), matvec=lambda v: solve(Mv(v.reshape(N, nb)))[..., 0].ravel(), dtype=complex)
th, VR = eigs(opR, k=6, which='LM', tol=1e-10)
muR = 1/th; o = np.argsort(abs(muR)); muR = muR[o]; VR = VR[:, o]
opL = LinearOperator((N*nb, N*nb), matvec=lambda v: (Mmask*solveH(v.reshape(N, nb))[..., 0]).ravel(), dtype=complex)
thL, VL = eigs(opL, k=6, which='LM', tol=1e-10)       # (M L^{-H}) l' = conj(1/mu) l' ; left vector l = L^{-H} l'
muL = np.conj(1/thL); oL = [int(np.argmin(abs(muL - m_))) for m_ in muR[:2]]
Lv = [solveH(VL[:, q].reshape(N, nb))[..., 0].ravel() for q in oL]
print(f" pencil mu nearest 0 (L v = mu M v; mu = -Floquet exponent mod i k Om): " + ", ".join(f"{m_.real:+.5f}{m_.imag:+.5f}i" for m_ in muR)
      + f"  [{time.time()-t0:.0f}s]; left match {[f'{muL[q]:.4f}' for q in oL]}", flush=True)
# exact d_tau xbar of the orbit on this grid: psi_k = i k c_k, omega likewise (base k=0 drops)
vt = np.zeros((N, nb), complex)
for kk, k in enumerate(ks):
    if abs(k) <= Jmax and k != 0:
        vt[:, PS(kk)] = (1j*k*FLD[k]['psi'])[:, M0 + ms] if Ms <= M0 else 0
        vt[:, OS(kk)] = (1j*k*FLD[k]['om'])[:, M0 + ms]
def ip(u, v): return np.sum(np.conj(u.reshape(N, nb))*wt*v.reshape(N, nb))
def nrm(u): return np.sqrt(abs(ip(u, u)))
V = [VR[:, 0], VR[:, 1]]
ov = [abs(ip(vt, v))/(nrm(vt)*nrm(v)) for v in V]
# residual of d_tau xbar in the FD Hill operator (interior omega rows), relative
Lvt = np.zeros((N, nb), complex)
for i in range(1, N - 1):
    A_, B_, C_ = blocks(i); Lvt[i] = A_ @ vt[i-1] + B_ @ vt[i] + C_ @ vt[i+1]
Lvt *= Mmask; ray = ip(vt, Lvt)/ip(vt, vt)
print(f" overlap |<d_tau xbar, v_1>| = {ov[0]:.4f}, with v_2: {ov[1]:.4f};  FD Rayleigh <vt, L vt>/<vt, vt> = {ray:.2e}, "
      f"||M L vt||/||vt|| = {nrm(Lvt)/nrm(vt):.2e}", flush=True)
# ---- bordered solves
Zc = solve(np.stack([Mv(v.reshape(N, nb))[..., 0] for v in V], -1))       # L^{-1} M v_j = v_j / mu_j
def inv(F, mode):
    z = solve(F)[..., 0].ravel() if F.ndim == 2 else F
    if mode == 'UNB': return z, None
    if mode == 'SPEC':
        co = [np.vdot(Lv[q], F.ravel())/(muR[q]*np.vdot(Lv[q], (Mmask*V[q].reshape(N, nb)).ravel())) for q in range(2)]
        return z - sum(co[q]*V[q] for q in range(2)), co
    nq = 2 if mode == 'NK' else 1
    Z = Zc[..., :nq].reshape(N*nb, nq)
    S = np.array([[ip(V[p], Z[:, q]) for q in range(nq)] for p in range(nq)]); rhs = np.array([ip(V[p], z) for p in range(nq)])
    aa = np.linalg.solve(S, rhs); return z - Z @ aa, aa
# ---- incoming families at harmonic k_in, source for all response harmonics
NT = 4*Ms + 8; th_ = 2*np.pi*np.arange(NT)/NT
Xg = r[:, None]*np.cos(th_); Yg = r[:, None]*np.sin(th_)
def tomodes(f): return (np.fft.fft(f, axis=1)/NT)[:, ms % NT]
def family(fam, k, x0=100.0):
    lam = 1j*k*OM
    if fam == 'U1': P = Yg.copy(); Pr = np.sin(th_)[None].repeat(N, 0); W = 0*P
    elif fam == 'U2': P = -Xg.copy(); Pr = -np.cos(th_)[None].repeat(N, 0); W = 0*P
    elif fam == 'S2': P = 2*Xg*Yg; Pr = 2*r[:, None]*np.sin(2*th_); W = 0*P
    elif fam == 'Wup':
        kap = np.sqrt(KW**2 + lam/NU + 0j); rr = np.hypot(Xg + x0, Yg)
        P = np.exp(KW*(Xg + x0) - kap*rr)*kve(0, kap*rr); k1 = np.exp(KW*(Xg + x0) - kap*rr)*kve(1, kap*rr)
        Px = KW*P - kap*(Xg + x0)/rr*k1; Py = -kap*Yg/rr*k1
        Pr = Px*np.cos(th_) + Py*np.sin(th_); W = -(lam/NU)*P - 2*KW*Px
        s = 1/np.max(np.abs(P[(r >= RCP) & (r <= RC)])); P, Pr, W = P*s, Pr*s, W*s
    return tomodes(P), tomodes(Pr), tomodes(W)
def rhs(fam, kin):
    Pm, Prm, Wm = family(fam, kin)
    Wr_in = np.gradient(Wm, r, axis=0); Wth_in = im*Wm; ur_in = im*Pm/r[:, None]; ut_in = -Prm
    F = np.zeros((N, nb), complex); kk_in = kin + Kc
    F[0, PS(kk_in)] = -Pm[0]; g1 = -Prm[0]; h0 = r[1] - r[0]; F[0, OS(kk_in)] = 2*h0*g1/h0**2 - g1
    for kk, k in enumerate(ks):
        j = k - kin
        if abs(j) > Jmax: continue
        f = FLD[j]; Ur = f['Ur'] - (e1['Ur'] if j == 0 else 0); Ut = f['Ut'] - (e1['Ut'] if j == 0 else 0)
        for i in range(1, N - 1):
            if chi[i] >= 1: continue
            s = (toep(Ur[i]) @ Wr_in[i] + toep(Ut[i]) @ Wth_in[i]/r[i] + toep(f['Wr'][i]) @ ur_in[i] + toep(f['Wth'][i]) @ ut_in[i]/r[i])
            F[i, OS(kk)] = -(1 - chi[i])*s
    return F, Pm
sel = (r >= RCP) & (r <= RC)
def h1_ring(p):   # p (N, nm) psi modes
    pr = np.gradient(p, r, axis=0); prr = np.gradient(pr, r, axis=0)
    ur = im*p/r[:, None]; ut = -pr; urr = np.gradient(ur, r, axis=0); utr = -prr
    g1 = im*ur/r[:, None] - ut/r[:, None]; g2 = im*ut/r[:, None] + ur/r[:, None]
    dens = np.sum(abs(ur)**2 + abs(ut)**2 + abs(urr)**2 + abs(utr)**2 + abs(g1)**2 + abs(g2)**2, 1)
    return np.sqrt(np.trapezoid((dens*2*np.pi*r)[sel], r[sel]))
def ring_all(z):
    z = z.reshape(N, nb); return np.array([h1_ring(z[:, PS(kk)]) for kk in range(nk)])
out = dict(Ms=Ms, Kc=Kc, Jmax=Jmax, N=N, hmax=HMAX, Rout=ROUT, S1=[RCP, RC], chi=[RA, RB], Omega=OM,
           mu=[[m_.real, m_.imag] for m_ in muR], overlap_dtau=ov, rho={}, rho_by_mode={})
MODES = ('UNB', 'PH', 'NK', 'SPEC')
for kin in KIN:
    row = {m_: {} for m_ in MODES}
    for fam in FAMS:
        t0 = time.time(); F, Pm = rhs(fam, kin); nin = h1_ring(Pm)
        z0 = solve(F)[..., 0].ravel(); s = []
        for mode in MODES:
            z, co = inv(z0 if mode != 'SPEC' else F, mode) if mode != 'SPEC' else inv(F, 'SPEC')
            if mode == 'SPEC': z = z0 - sum(co[q]*V[q] for q in range(2))
            rk = ring_all(z); row[mode][fam] = float(np.sqrt(np.sum(rk**2))/nin)
            s.append(f"{mode}={row[mode][fam]:.3e}" + (f"(|a|={np.max(np.abs(co)):.1e})" if co is not None else ""))
            if mode == 'NK': byk = rk/nin
        print(f" k_in={kin} {fam:4s}: " + "  ".join(s) + "  | NK by harmonic k=" + ",".join(f"{k}:{v:.1e}" for k, v in zip(ks, byk)) + f"  {time.time()-t0:.0f}s", flush=True)
    out['rho_by_mode'][kin] = row; out['rho'][kin] = row['NK']
# ---- power iteration: ||inverse|| omega-rows (l2 of interior data, weighted) -> omega L2(r dr)
def pnorm(mode, it=15):
    """largest singular value of T = W^{1/2} Inv W_f^{-1/2}, data on interior omega rows, by power iteration on T^H T."""
    rng = np.random.default_rng(1); f = Mmask*(rng.standard_normal((N, nb)) + 1j*rng.standard_normal((N, nb)))
    wsq = np.where(Mmask > 0, np.sqrt(wt + 1e-300), 1.0); est = 0
    den = [np.vdot(Lv[q], (Mmask*V[q].reshape(N, nb)).ravel()) for q in range(2)]
    nq = 2
    Z = Zc.reshape(N*nb, 2); S = np.array([[ip(V[p], Z[:, q]) for q in range(nq)] for p in range(nq)])
    Wv = np.stack([(wt*V[p].reshape(N, nb)).ravel() for p in range(nq)], 1)
    for _ in range(it):
        f = f/np.sqrt(np.sum(abs(f)**2)); fw = (f/wsq).ravel()
        z = solve(fw.reshape(N, nb))[..., 0].ravel()
        if mode == 'SPEC': z = z - sum(np.vdot(Lv[q], fw)/(muR[q]*den[q])*V[q] for q in range(2))
        if mode == 'NK': z = z - Z @ np.linalg.solve(S, Wv.conj().T @ z)
        est = np.sqrt(abs(np.sum(wt.ravel()*abs(z)**2)))
        g = wt.ravel()*z
        if mode == 'NK': g = g - Wv @ np.linalg.solve(S.conj().T, Z.conj().T @ g)
        y = solveH(g.reshape(N, nb))[..., 0].ravel()
        if mode == 'SPEC': y = y - sum(Lv[q]*np.vdot(V[q], g)/np.conj(muR[q]*den[q]) for q in range(2))
        f = Mmask*(y.reshape(N, nb))/wsq
    return float(est)
if os.environ.get('S3B_PNORM', '1') == '1':
    out['pnorm'] = {m_: pnorm(m_) for m_ in ('UNB', 'NK', 'SPEC')}
    print(" power-iteration ||inv|| (interior omega data L2(r dr) -> omega L2(r dr)): " + str({k: f"{v:.3e}" for k, v in out['pnorm'].items()}), flush=True)
tag = f"s3b_rhoR_M{Ms}_K{Kc}_J{Jmax}_h{HMAX}_R{int(ROUT)}" + (f"_om{OM:.4f}" if 'S3B_OM' in os.environ else '')
json.dump(out, open(tag + '.json', 'w'), indent=1); print(" ->", tag + '.json')
