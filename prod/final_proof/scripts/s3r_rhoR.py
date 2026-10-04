"""s3r_rhoR.py -- 138 §2: the inner-edge reflection rho_R' (REQUIREMENT R', Lemma 127-Y/127-A(iii)) computed directly.

Definition (derived in 138 §2.1 from 112's X-hat = L_w^{-1}, L_w = L_ext + chi_w B_w, whole plane, NO inner boundary):
    R := X-hat g - C^T g = -u_sc,   L u_sc = -(1 - chi_w) B_w u_in  (1 < r),   u_sc = -u_in at r = 1,  u_sc outgoing,
  u_in := X-hat g, which on r < rho_a (chi_w = 0) is a homogeneous Oseen-e1 field REGULAR in the core (data g beyond rho_c).
    rho_R'(family) := ||u_sc||_{H1(S1)} / ||u_in||_{H1(S1)},   S1 = [rc', rc].
Model (IND, flagged in 138): L = linearisation about the TIME-MEAN of the real orbit pol_k16 (c_{k=0} + base), per harmonic
k with lambda = i k Omega (the k != 0 orbit harmonics' coupling is dropped, as in gal_pc 'oseen'); curl form of the source,
chi_w cut applied to the vorticity source; outer boundary Rout: omega = 0, psi Laplace-DtN (psi' + |m| psi / r = 0; m = 0: psi = 0).
Discretisation: Fourier in theta (|m| <= Ms, 3/2-padded products), 2nd-order FD in r on a graded grid, block-tridiagonal
direct solve.  Families u_in (exact Oseen-e1, regular in r < rho_a):
   U1 : uniform e1       (psi = y)           U2 : uniform e2 (psi = -x)        S2 : strain, psi = r^2 sin 2th = 2xy
   Wup: wake of an Oseen source at (-x0, 0) (x0 = 100 > Rout), psi = e^{K(x+x0)} K0(kap|x-x0|) (upstream exterior datum; vortical)
usage: python3 s3r_rhoR.py [Ms=64] [hmax=0.12] [Rout=70] [rc'=37] [rc=50] [rho_a=28.9] [rho_b=34.7]   FLOAT."""
import sys, os, json, time, numpy as np
from scipy.special import kve
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import gal_checks as gch, gal_bc
a = [float(v) for v in sys.argv[1:]]
Ms = int(a[0]) if len(a) > 0 else 64
HMAX = a[1] if len(a) > 1 else 0.12
ROUT = a[2] if len(a) > 2 else 70.0
RCP = a[3] if len(a) > 3 else 37.0
RC = a[4] if len(a) > 4 else 50.0
RA = a[5] if len(a) > 5 else 28.9
RB = a[6] if len(a) > 6 else 34.7
NU = 2/65; KW = 1/(2*NU)
FREQ = None   # set by env S3R_FREQS (resonance scan): lambda = i*freq instead of i*k*Omega
KS = [int(v) for v in os.environ.get('S3R_KS', '0,1,2').split(',')]
FAMS = os.environ.get('S3R_FAMS', 'U1,U2,S2,Wup').split(',')
x, meta = gch.load('/root/cyl/dnsval/pol_k16.npz')
be = gch.CoreBackend(gch.size_of(meta['size'])); x = be.validate(x); c, OM = be.unpack(x); b = be.basis; M0 = be.M; K0 = be.K
# ---- radial grid
r = [1.0]; h = 0.01
while r[-1] < ROUT:
    r.append(min(r[-1] + h, ROUT)); h = min(h*1.06, HMAX)
r = np.array(r); N = len(r)
# ---- time-mean stream function modes psibar[m, d, i] (d = 0..3)
ms = np.arange(-Ms, Ms + 1); nm = len(ms)
PB = np.zeros((4, 2*M0 + 1, N), complex)
for d in range(4):
    PB[d] = c[K0] @ b.eval(r, d).T
for m_, g in gal_bc.base_modes(r).items():
    PB[:, M0 + m_] += g
mb = np.arange(-M0, M0 + 1)
# physical time-mean fields on a padded theta grid
NT = 3*Ms + 3*M0 + 4; NT += NT % 2; th = 2*np.pi*np.arange(NT)/NT
E = np.exp(1j*np.outer(mb, th))                      # (2M0+1, NT)
def phys(coef): return np.real(np.einsum('mi,mt->it', coef, E))
psi_th = phys(1j*mb[:, None]*PB[0]); psi_r = phys(PB[1])
Ur = psi_th/r[:, None]; Ut = -psi_r                                     # u_r = psi_th / r, u_th = -psi_r
lap = PB[2] + PB[1]/r - mb[:, None]**2*PB[0]/r**2                       # Omega_bar = -lap
dlap = PB[3] + PB[2]/r - PB[1]/r**2 - mb[:, None]**2*(PB[1]/r**2 - 2*PB[0]/r**3)
Wr = phys(-dlap); Wth = phys(-1j*mb[:, None]*lap)                      # dOmega/dr, dOmega/dtheta
def tomodes(f):   # (N, NT) physical -> (N, nm) modes |m| <= Ms
    F = np.fft.fft(f, axis=1)/NT
    return F[:, ms % NT]
chi = np.clip((r - RA)/(RB - RA), 0, 1); chi = chi*chi*(3 - 2*chi)   # chi_w (C^1 radial cut)
# ---- convolution matrices per radius: coefficient field a(theta) -> (nm x nm) Toeplitz, T[m, m'] = a_{m - m'}
def toep(f):      # f (N, NT) physical
    F = np.fft.fft(f, axis=1)/NT
    idx = (ms[:, None] - ms[None, :]) % NT
    return F[:, idx]                                   # (N, nm, nm)
T_Ur, T_Ut, T_Wr, T_Wth = toep(Ur), toep(Ut), toep(Wr), toep(Wth)
im = 1j*ms
# ---- FD weights (nonuniform central)
hm = np.r_[np.nan, np.diff(r)]; hp = np.r_[np.diff(r), np.nan]
def fdw(i):
    a_, b_ = hm[i], hp[i]
    d1 = np.array([-b_/(a_*(a_+b_)), (b_-a_)/(a_*b_), a_/(b_*(a_+b_))])
    d2 = np.array([2/(a_*(a_+b_)), -2/(a_*b_), 2/(b_*(a_+b_))])
    return d1, d2

def solve(k, fam, x0=100.0):
    lam = 1j*k*OM if FREQ is None else 1j*FREQ
    # incoming field on the grid: psi_in (N, NT) and its r-derivative, omega_in
    X = r[:, None]*np.cos(th); Y = r[:, None]*np.sin(th)
    if fam == 'U1': P = Y.copy(); Pr = np.sin(th)[None].repeat(N, 0); W = 0*P
    elif fam == 'U2': P = -X.copy(); Pr = -np.cos(th)[None].repeat(N, 0); W = 0*P
    elif fam == 'S2': P = 2*X*Y; Pr = 2*r[:, None]*np.sin(2*th); W = 0*P
    elif fam == 'Wup':
        kap = np.sqrt(KW**2 + lam/NU + 0j); rr = np.hypot(X + x0, Y)
        P = np.exp(KW*(X + x0) - kap*rr)*kve(0, kap*rr)
        k1 = np.exp(KW*(X + x0) - kap*rr)*kve(1, kap*rr)
        Px = KW*P - kap*(X + x0)/rr*k1; Py = -kap*Y/rr*k1
        Pr = Px*np.cos(th) + Py*np.sin(th)
        W = -(lam/NU)*P - 2*KW*Px          # Delta theta = 2K theta_x + (lam/nu) theta  =>  omega = -Delta psi
        s = 1/np.max(np.abs(P[(r >= RCP) & (r <= RC)]))
        P, Pr, W = P*s, Pr*s, W*s
    Pm = tomodes(P); Prm = tomodes(Pr); Wm = tomodes(W)
    # source S = -(1 - chi_w) [ (Ubar - e1).grad omega_in + u_in . grad Omega_bar ]
    Pth = np.real(np.fft.ifft(_pad(1j*ms*Pm), axis=1))*NT
    uin_r = Pth/r[:, None]; uin_t = -Pr
    Wr_in = np.gradient(W, r, axis=0); Wth_in = np.real(np.fft.ifft(_pad(1j*ms*Wm), axis=1))*NT if fam == 'Wup' else 0*W
    e1r, e1t = np.cos(th), -np.sin(th)
    S = -(1 - chi[:, None])*((Ur - e1r)*Wr_in + (Ut - e1t)*Wth_in/r[:, None] + uin_r*Wr + uin_t*Wth/r[:, None])
    Sm = tomodes(S)
    # ---- block tridiagonal assembly: z_i = [psi (nm), omega (nm)]
    n2 = 2*nm; I = np.eye(nm); Z = np.zeros((nm, nm), complex)
    A = np.zeros((N, n2, n2), complex); B = np.zeros_like(A); C = np.zeros_like(A); F = np.zeros((N, n2), complex)
    # wall i = 0: psi_0 = -psi_in(1); omega_0 = -2(psi_1 - psi_0 - h g1)/h^2 - g1 + m^2 psi_0 (Thom), g1 = -psi_in'(1)
    h0 = r[1] - r[0]; g0 = -Pm[0]; g1 = -Prm[0]
    B[0][:nm, :nm] = I; F[0][:nm] = g0
    B[0][nm:, nm:] = I; B[0][nm:, :nm] = -np.diag(2/h0**2 + ms**2); C[0][nm:, :nm] = 2/h0**2*I
    F[0][nm:] = 2*h0*g1/h0**2 - g1
    for i in range(1, N - 1):
        d1, d2 = fdw(i); ri = r[i]
        L = [d2[j] + d1[j]/ri for j in range(3)]                           # radial part of Laplacian
        # eq1: -(psi'' + psi'/r - m^2 psi/r^2) - omega = 0
        for j, blk in enumerate((A[i], B[i], C[i])):
            blk[:nm, :nm] = -L[j]*I + (j == 1)*np.diag(ms**2/ri**2)
        B[i][:nm, nm:] = -I
        # eq2: lam w + Ur w_r + Ut/r (im) w + (im psi/r) Wr - psi_r Wth/r - nu (w'' + w'/r - m^2 w/r^2) = S
        for j, blk in enumerate((A[i], B[i], C[i])):
            blk[nm:, nm:] = d1[j]*T_Ur[i] - nu_lap(L[j], j, ri)
            blk[nm:, :nm] = -d1[j]*T_Wth[i]/ri
        B[i][nm:, nm:] += lam*I + (T_Ut[i]*im[None, :])/ri
        B[i][nm:, :nm] += (T_Wr[i]*im[None, :])/ri
        F[i][nm:] = Sm[i]
    # outer i = N-1: omega = 0 ; psi DtN (psi_N - psi_{N-1})/h + |m| psi_N / R = 0, m = 0: psi = 0
    hN = r[-1] - r[-2]; iN = N - 1
    dg = np.where(ms == 0, 1.0, 1/hN + abs(ms)/r[-1]); og = np.where(ms == 0, 0.0, -1/hN)
    B[iN][:nm, :nm] = np.diag(dg); A[iN][:nm, :nm] = np.diag(og); B[iN][nm:, nm:] = I
    zs = btsolve(A, B, C, F)
    psi, om = zs[:, :nm], zs[:, nm:]
    return psi, Pm, Prm

def nu_lap(Lj, j, ri):
    return NU*(Lj*np.eye(nm) - (j == 1)*np.diag(ms**2/ri**2))

def _pad(Fm):   # (N, nm) modes -> (N, NT) full FFT array (for ifft)
    out = np.zeros((Fm.shape[0], NT), complex); out[:, ms % NT] = Fm; return out

def btsolve(A, B, C, F):
    N = len(B); Bp = [None]*N; Fp = [None]*N
    Bp[0] = B[0].copy(); Fp[0] = F[0].copy()
    G = [None]*N
    for i in range(1, N):
        G[i-1] = np.linalg.solve(Bp[i-1], np.column_stack([C[i-1], Fp[i-1]]))
        Bp[i] = B[i] - A[i] @ G[i-1][:, :-1]; Fp[i] = F[i] - A[i] @ G[i-1][:, -1]
    z = np.zeros((N, B.shape[1]), complex); z[-1] = np.linalg.solve(Bp[-1], Fp[-1])
    for i in range(N - 2, -1, -1):
        z[i] = G[i][:, -1] - G[i][:, :-1] @ z[i+1]
    return z

def h1_ring(psi_m, r1, r2):
    """H1(S1) norm of u from psi modes (N, nm): components of grad u in the polar frame, Parseval."""
    sel = (r >= r1) & (r <= r2); rr = r[sel]
    p = psi_m; pr = np.gradient(p, r, axis=0); prr = np.gradient(pr, r, axis=0)
    ur = im*p/r[:, None]; ut = -pr
    urr = np.gradient(ur, r, axis=0); utr = -prr
    g1 = im*ur/r[:, None] - ut/r[:, None]; g2 = im*ut/r[:, None] + ur/r[:, None]
    dens0 = np.sum(abs(ur)**2 + abs(ut)**2, 1); dens1 = np.sum(abs(urr)**2 + abs(utr)**2 + abs(g1)**2 + abs(g2)**2, 1)
    w = 2*np.pi*rr
    return np.sqrt(np.trapezoid((dens0 + dens1)[sel]*w, rr))

if __name__ == '__main__':
    print(f"s3r_rhoR  Ms={Ms} N_r={N} hmax={HMAX} Rout={ROUT}  S1=[{RCP},{RC}]  chi_w: 0 at {RA} -> 1 at {RB}  Omega={OM:.8f}")
    out = {}
    fq = os.environ.get('S3R_FREQS')
    if fq:
        for f in map(float, fq.split(',')):
            FREQ = f
            for fam in FAMS:
                psc, Pm, Prm = solve(1, fam); print(f" freq={f:.4f} (k*Omega) {fam}: rho_R'(S1) = {h1_ring(psc, RCP, RC)/h1_ring(Pm, RCP, RC):.3e}", flush=True)
        sys.exit(0)
    for k in KS:
        row = {}
        for fam in FAMS:
            t0 = time.time(); psc, Pm, Prm = solve(k, fam)
            nin = h1_ring(Pm, RCP, RC); nsc = h1_ring(psc, RCP, RC)
            row[fam] = nsc/nin
            # decomposition diagnostics: the m-content of the reflection on S1 and its value near rho_0
            print(f" k={k} {fam:4s}: rho_R'(S1) = {nsc/nin:.3e}   (||u_sc||={nsc:.3e}, ||u_in||={nin:.3e}; |psi_sc| at r=20: {np.max(abs(psc[np.argmin(abs(r-20))])):.2e})  {time.time()-t0:.0f}s", flush=True)
        out[k] = row
    json.dump(dict(Ms=Ms, N=N, hmax=HMAX, Rout=ROUT, S1=[RCP, RC], chi=[RA, RB], rho=out),
              open(f's3r_rhoR_M{Ms}_h{HMAX}_R{int(ROUT)}_k{"".join(map(str, KS))}.json', 'w'), indent=1)
