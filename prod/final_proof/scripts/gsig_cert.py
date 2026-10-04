"""B7b / doc 100: gamma_Sigma certification -- STAGE B (float with rigorous error accounting).

Per psi-mode m (0..M, M = 603) and the doc80 layout (29 elements incl. lift element):
  J    = gal_basis interior space (C^2 vertex fns, wall psi'' fn, bubbles n <= p_e-6)
  T_N  = bubbles p_e-5 .. K_e-6 on each element (element npz from gsig_elem.py)
  T_inf= closure of bubbles n >= K_e-5 (never assembled)
Checks (both by verified Cholesky, Demmel/Higham backward-error bound + explicit a-priori
error terms for every float operation and every arb radius):
 (1) A_X - lam * A_J  >= 0   on X = J (+) T_N       =>  dist(j,T_N)^2 >= lam a(j)   (after t -> -t)
 (2) lamR * A_X - sum_e kap_e^2 ||R_e x||^2 >= 0     =>  cos^2(X, T_inf) <= lamR
 =>  sin^2_m(J, T_B) >= lam (1 - lamR).
Usage:
  python3 gsig_cert.py DIR est  m1,m2,...          float bisection estimates of lam, lamR (not a proof)
  python3 gsig_cert.py DIR cert LAM LAMR m0 m1     certify fixed (LAM, LAMR) for all m in [m0, m1]
"""
import sys, os, glob, time, json, math
import numpy as np
from scipy.linalg import solve_triangular, cholesky, LinAlgError
from math import comb, factorial

U = 2.0**-53
def gam(n): return n*U/(1-n*U)

# energy row coefficients: D(Lx) = sum_i dco_i(m2,h) s^(3-i) x^(i);  Lx = sum_i lco_i s^(2-i) x^(i)
def dco(m2, h): return [2*m2, -(1+m2)/h, 1/h**2, 1/h**3]
def lco(m2, h): return [-m2, 1/h, 1/h**2, 0.0]
GC = {0: {1: 64, 2: -20, 3: 1}, 1: {0: -9, 1: -45, 2: 9}, 2: {0: 9, 1: 21, 2: -3},
      3: {0: -6, 1: -6}, 4: {0: 3, 1: 3}, 5: {0: -3}, 6: {0: -1}}
GH = {0: 1, 1: 0, 2: -1, 3: -2, 4: -3, 5: -4, 6: -5}          # c_k = GC_k(m2) * h^GH_k * s^(5-k)
def gabs(k, m2, h): return sum(abs(v)*m2**j for j, v in GC[k].items())*h**GH[k]

def tail(P, c, h, J):
    """sup_{|xi|<=1} |s^P - (Taylor_J in xi of s^P)|, s = 1/(c+h xi), P >= 1 (rigorous upper bound)."""
    rho = h/c
    return c**(-P)*rho**(J+1)*comb(J+P, P-1)*factorial(P-1)/(1-rho)**P*(1+1e-12)

def theta(K):
    """||t^(j)|| <= th_j ||t'''|| on T_inf = {t in H0^3, t _|_ P_{K-6}}; I-norm bound on span{p_k, k>=n0}."""
    ab = lambda n0: 1/math.sqrt((2*n0+1)*(2*n0+3)) + 1/math.sqrt((2*n0-1)*(2*n0+1))
    t2 = ab(K-2); t1 = t2*ab(K-3); t0 = t1*ab(K-4)
    return t0*(1+1e-12), t1*(1+1e-12), t2*(1+1e-12)

class Layout:
    def __init__(self, d):
        fs = sorted(glob.glob(os.path.join(d, 'elem_*_N*.npz')))
        byE = {}
        for f in fs:
            z = np.load(f); byE[int(z['E'])] = {k: z[k] for k in z.files}
        assert sorted(byE) == list(range(29)), sorted(byE)
        self.el = [byE[e] for e in range(29)]
        ne = 29
        # global dofs: node dofs, then per-element interior (bubbles)
        self.nodemap = {}
        g = 0
        for i in range(ne+1):
            for q in range(3):
                if i == 0 and q < 2: continue
                if i == ne: continue
                self.nodemap[(i, q)] = g; g += 1
        self.nn = g
        self.loc = []     # per element: list of (local index, global index or None), J flag
        for e, z in enumerate(self.el):
            K = int(z['K']); p = int(z['p']); nl = K+1
            gl = []; isJ = []
            for b in range(6):
                side, q = divmod(b, 3)
                gl.append(self.nodemap.get((e+side, q))); isJ.append(True)
            for nb in range(K-5):
                gl.append(g); g += 1; isJ.append(nb <= p-6)
            self.loc.append((np.array([x if x is not None else -1 for x in gl]), np.array(isJ)))
        self.n = g

    def elem_rows(self, e, m):
        z = self.el[e]; m2 = float(m)*m; h = float(z['h']); c = float(z['c'])
        s = z['s']; xi = z['xi']; r = c + h*xi; w = z['w']
        V = [z['V%d' % k] for k in range(4)]; Vr = [z['V%d_rad' % k] for k in range(4)]
        dc = dco(m2, h); lc = lco(m2, h)
        DL = sum((dc[i]*s**(3-i))[:, None]*V[i] for i in range(4))
        LL = sum((lc[i]*s**(2-i))[:, None]*V[i] for i in range(3))
        dDL = sum((abs(dc[i])*s**(3-i))[:, None]*(Vr[i] + 12*U*np.abs(V[i])) for i in range(4))*(1+1e-12)
        dLL = sum((abs(lc[i])*s**(2-i))[:, None]*(Vr[i] + 12*U*np.abs(V[i])) for i in range(3))*(1+1e-12)
        W1 = w*h*r; W2 = m2*w*h*s
        relW = np.max(z['w_rad']/w) + 8*U
        return DL, LL, dDL, dLL, W1, W2, relW

    def assemble(self, m, want_R=False):
        """returns list of per-element float local matrices A_e, plus error data"""
        out = []
        for e, z in enumerate(self.el):
            DL, LL, dDL, dLL, W1, W2, relW = self.elem_rows(e, m)
            A = DL.T @ (DL*W1[:, None]) + LL.T @ (LL*W2[:, None])
            item = dict(A=A, DL=DL, LL=LL, dDL=dDL, dLL=dLL, W1=W1, W2=W2, relW=relW)
            if want_R:
                m2 = float(m)*m
                R = sum(m2**j*z['R%d' % j] for j in range(4))
                dR = sum(m2**j*(z['R%d_rad' % j] + 8*U*np.abs(z['R%d' % j])) for j in range(4))*(1+1e-12)
                item['R'] = R; item['dR'] = dR
            out.append(item)
        return out

    def scaling(self, items):
        d = np.zeros(self.n)
        for e, it in enumerate(items):
            gl, _ = self.loc[e]; A = it['A']
            for b, g in enumerate(gl):
                if g >= 0: d[g] += A[b, b]
        assert np.all(d > 0)
        return 4.0**np.round(np.log(d)/np.log(4.0))     # exact power-of-4 scaling (sqrt exact)

    def errA(self, m, items, dsc):
        """rigorous bound on || D^-1/2 (A_true - A_fl) D^-1/2 ||_2 (sum over elements)."""
        tot = 0.0
        for e, (it, z) in enumerate(zip(items, self.el)):
            gl, _ = self.loc[e]; ok = gl >= 0
            dinv = np.where(ok, 1.0/dsc[np.where(ok, gl, 0)], 0.0)
            Q = len(z['w'])
            for X, dX, W in ((it['DL'], it['dDL'], it['W1']), (it['LL'], it['dLL'], it['W2'])):
                FX = math.sqrt(np.sum((X**2*W[:, None]) @ dinv)); Fd = math.sqrt(np.sum((dX**2*W[:, None]) @ dinv))
                tot += (2*FX*Fd + Fd**2 + (it['relW'] + gam(Q+4))*FX**2)*(1+1e-10)
            # Taylor-truncation quadrature error: alpha_ij = h(dco_i dco_j + m2 lco_i lco_j) s^(5-i-j)
            m2 = float(m)*m; h = float(z['h']); c = float(z['c']); J = int(z['JT'])
            dc = dco(m2, h); lc = lco(m2, h)
            Nt = [math.sqrt(np.sum(z['N2_%d' % k]*dinv)) for k in range(4)]
            for i in range(4):
                for j in range(4):
                    P = 5-i-j
                    if P < 1: continue
                    al = h*(abs(dc[i]*dc[j]) + m2*abs(lc[i]*lc[j]))
                    tot += 2*al*tail(P, c, h, J)*Nt[i]*Nt[j]*(1+1e-10)
        return tot

    def kappa(self, e, m):
        z = self.el[e]; K = int(z['K']); h = float(z['h']); a = float(z['a'])
        t0, t1, t2 = theta(K); rho = h/a; mu = m*h/a
        eps = rho*t2 + (rho**2 + mu**2)*t1 + 2*mu**2*rho*t0
        assert eps < 1
        return h**5/(a*(1-eps)**2)*(1+1e-12), eps      # dual form: <f,t> <= ||T3 f|| ||t^(3)||

    def chol_check(self, locmats, diag_shift, dsc):
        """verified PSD test: fl-Cholesky of (D^-1/2 M D^-1/2 - shift I) in interior-first block order.
        locmats: per element local (unscaled) float matrix; returns (ok, trace)."""
        Nm = np.zeros((self.nn, self.nn)); tr = 0.0
        for e, M in enumerate(locmats):
            gl, _ = self.loc[e]
            sc = np.where(gl >= 0, 1/np.sqrt(dsc[np.where(gl >= 0, gl, 0)]), 0.0)
            Ms = M*sc[:, None]*sc[None, :]                  # exact (powers of 2)
            nod = np.where(gl[:6] >= 0)[0]; itr = np.arange(6, len(gl))
            Bi = Ms[np.ix_(itr, itr)] - diag_shift*np.eye(len(itr))
            tr += np.trace(Bi) + np.trace(Ms[np.ix_(nod, nod)])      # input-matrix trace
            try:
                L = cholesky(Bi, lower=True)
            except LinAlgError:
                return False, None
            if not np.all(np.isfinite(L)) or np.any(np.diag(L) <= 0): return False, None
            Ci = Ms[np.ix_(itr, nod)]
            Wt = solve_triangular(L, Ci, lower=True)
            gi = gl[nod]
            Nm[np.ix_(gi, gi)] += Ms[np.ix_(nod, nod)] - Wt.T @ Wt
        Nm -= diag_shift*np.eye(self.nn); tr -= diag_shift*self.nn
        try:
            L = cholesky(Nm, lower=True)
        except LinAlgError:
            return False, None
        return bool(np.all(np.isfinite(L)) and np.all(np.diag(L) > 0)), tr

    # ---------- the two tests ----------
    def mats1(self, items, lam):
        mats = []
        for e, it in enumerate(items):
            _, isJ = self.loc[e]
            A = it['A'].copy(); JJ = np.ix_(isJ, isJ)
            A[JJ] = A[JJ] - lam*it['A'][JJ]
            mats.append(A)
        return mats

    def T3(self, e):
        """(I^3)^T restricted: maps orthonormal-Legendre coeffs of f (modes K-5..K+JT) to the coeffs
        (modes >= K-2) of the Riesz vector of t^(3) -> <f, t>, t in T_inf: |<f,t>| <= ||T3 f|| ||t^(3)||."""
        if not hasattr(self, '_T3'): self._T3 = {}
        if e not in self._T3:
            z = self.el[e]; K = int(z['K']); JT = int(z['JT'])
            lo = K-8; hi = K+JT+3; nn = hi-lo+1
            IT = np.zeros((nn, nn))
            for k in range(lo, hi+1):
                i = k-lo
                if k+1 <= hi: IT[i, i+1] = 1/math.sqrt((2*k+1)*(2*k+3))
                if k-1 >= lo: IT[i, i-1] = -1/math.sqrt((2*k-1)*(2*k+1))
            Em = np.zeros((nn, JT+6)); Em[3:3+JT+6, :] = np.eye(JT+6)
            T = (IT@IT@IT@Em)[(K-2)-lo:, :]
            Ta = (np.abs(IT)@np.abs(IT)@np.abs(IT)@Em)[(K-2)-lo:, :]
            self._T3[e] = (T, Ta)
        return self._T3[e]

    def mats2(self, m, items, lamR, dsc, eta=1e-3):
        mats = []; tauG = 0.0
        for e, (it, z) in enumerate(zip(items, self.el)):
            gl, _ = self.loc[e]; ok = gl >= 0
            dinv = np.where(ok, 1.0/dsc[np.where(ok, gl, 0)], 0.0)
            kap2, eps = self.kappa(e, m)
            T, Ta = self.T3(e)
            R = T @ it['R']
            Ra = Ta @ np.abs(it['R'])
            G = R.T @ R
            m2 = float(m)*m; h = float(z['h']); c = float(z['c']); J = int(z['JT']); K = int(z['K'])
            t0 = theta(K)[0]
            eR = math.sqrt(np.sum(((Ta @ it['dR'])**2) @ dinv)) + gam(J+20)*3*math.sqrt(np.sum((Ra**2) @ dinv))
            Sk = [math.sqrt(np.sum(z['Linf_%d' % k]**2*dinv)) for k in range(6)]
            Dg = sum(gabs(k, m2, h)*tail(5-k, c, h, J)*Sk[k] for k in range(5))  # k=5,6 exact
            epse = eR + t0*2*math.sqrt(2)*Dg
            FR2 = np.sum((Ra**2) @ dinv)
            tauG += kap2*((1+1/eta)*epse**2 + (1+eta)*(gam(R.shape[0]+2) + 4*U)*FR2)*(1+1e-10)
            mats.append(lamR*it['A'] - kap2*(1+eta)*G)
        return mats, tauG

def estimate(lay, m, tol=2e-4):
    items = lay.assemble(m, want_R=True); dsc = lay.scaling(items)
    lo, hi = 0.0, 1.0
    while hi - lo > tol:
        mid = (lo+hi)/2
        ok, _ = lay.chol_check(lay.mats1(items, mid), 0.0, dsc)
        lo, hi = (mid, hi) if ok else (lo, mid)
    lam = lo
    lo, hi = 1e-8, 1e3
    while hi/lo > 1.1:
        mid = math.sqrt(lo*hi)
        mats, _ = lay.mats2(m, items, mid, dsc)
        ok, _ = lay.chol_check(mats, 0.0, dsc)
        lo, hi = (lo, mid) if ok else (mid, hi)
    return lam, hi

def certify(lay, m, LAM, LAMR, fac=4.0):
    """rigorous: returns ok iff both verified-Cholesky tests pass with all error terms covered."""
    items = lay.assemble(m, want_R=True); dsc = lay.scaling(items)
    EA = lay.errA(m, items, dsc)
    n = lay.n
    formA = 0.0          # forming/scatter rounding of sum_e A_e (scaled), Frobenius per element
    for e, it in enumerate(items):
        gl, _ = lay.loc[e]; ok = gl >= 0
        sc = np.where(ok, 1/np.sqrt(lay_dsc_safe(dsc, gl)), 0.0)
        formA += np.linalg.norm(np.abs(it['A'])*sc[:, None]*sc[None, :])*2*U
    # (1)  A - LAM A_J >= 0
    need1 = (1+LAM)*(EA + formA)
    sh1 = fac*need1 + 4*gam(n+1)*n + 1e-13
    good, tr = lay.chol_check(lay.mats1(items, LAM), sh1, dsc)
    if not good: return False, dict(test=1, EA=EA, sh1=sh1)
    E3 = gam(n+1)/(1-gam(n+1))*abs(tr) + 2*U*(1+sh1)
    if not sh1 > need1 + E3: return False, dict(test=1, EA=EA, sh1=sh1, E3=E3)
    # (2)  LAMR A - sum kap^2 (1+eta) G - tau I >= 0
    mats, tauG = lay.mats2(m, items, LAMR, dsc)
    need2 = LAMR*(EA + formA) + tauG
    sh2 = fac*need2 + 4*gam(n+1)*n + 1e-13
    good, tr2 = lay.chol_check(mats, sh2, dsc)
    if not good: return False, dict(test=2, EA=EA, tauG=tauG, sh2=sh2)
    E3b = gam(n+1)/(1-gam(n+1))*abs(tr2) + 2*U*(1+sh2)
    if not sh2 > need2 + E3b: return False, dict(test=2, E3b=E3b, sh2=sh2)
    epsm = max(lay.kappa(e, m)[1] for e in range(29))
    return True, dict(EA='%.1e' % EA, tauG='%.1e' % tauG, sh1='%.1e' % sh1, sh2='%.1e' % sh2, E3='%.1e' % E3, eps_max='%.3f' % epsm)

def lay_dsc_safe(dsc, gl):
    return dsc[np.where(gl >= 0, gl, 0)]

if __name__ == '__main__':
    d = sys.argv[1]; mode = sys.argv[2]
    lay = Layout(d)
    print('# layout: n =', lay.n, ' node dofs', lay.nn, ' K_e =', [int(z['K']) for z in lay.el]); sys.stdout.flush()
    t0 = time.time()
    if mode == 'est':
        for m in [int(x) for x in sys.argv[3].split(',')]:
            lam, lamR = estimate(lay, m)
            print('m=%4d  lam(J,T_N)=%.5f  lamR=%.3e  => sin2 >= %.5f   (float est, %.0f s)' % (m, lam, lamR, lam*(1-lamR), time.time()-t0)); sys.stdout.flush()
    elif mode == 'cert':
        LAM = float(sys.argv[3]); LAMR = float(sys.argv[4]); m0, m1 = int(sys.argv[5]), int(sys.argv[6])
        bad = []
        for m in range(m0, m1+1):
            ok, info = certify(lay, m, LAM, LAMR)
            if not ok: bad.append(m)
            if (not ok) or m % 50 == 0 or m == m1:
                print('m=%4d  %s  %s  (%.0f s)' % (m, 'CERT' if ok else 'FAIL', info, time.time()-t0)); sys.stdout.flush()
        print('# RESULT m in [%d,%d]: LAM=%.6g LAMR=%.6g  sin2 >= %.6g ; failures: %s' % (m0, m1, LAM, LAMR, LAM*(1-LAMR), bad))
