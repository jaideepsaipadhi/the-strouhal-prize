"""145 / gamma_Sigma certificate -- STAGE B (per psi-mode m; float + rigorous error accounting).

Space X_m = J_m (+) T_N,m on the doc80 layout (29 elements, global M = 603), T_m = T_N (+) T_inf.
For lam, test  M(lam) := A~_X - R - lam * E_J A~ E_J  >= 0   (E_J = restriction to J dofs), where
  A~ = sum_e a~_e (element matrices from gsc_elem.py, polynomial weight tau_J),
  R  = sum_e K_e C_e W C_e^T  (|a~(y, t_inf)|^2 <= R(y) a~(t_inf); 145 Lemma 3).
M(lam) >= 0  ==>  dist_a~(j, T)^2 >= lam a~(j)  ==>  sin^2_a(J_m, T_m) >= lam (1-eta)/(1+eta).
PSD is verified by element-wise static condensation: interior bubbles are eliminated per element (Lemma 1:
at global M every T function is an element bubble), leaving one small global nodal matrix.  Backward-error
bounds: Higham Thm 10.3 (Cholesky), 8.5 (triangular solves), plus arb radii of the inputs.
Nodal bases: 'N' = gal_basis vertex functions; 'U' = value functions replaced by cumulative
U_i = sum_{k>=i} (i,0) (= 1 on [x_i, 100]); U removes the m = 0 near-null direction (constants).
J variants: 'core' = CORE (node r=100: only the m=0 flux dof), 'lift' = CORE u LIFT (float only: the free
end makes the scaled Gram near-singular; see 145 sec 4).  Pairing 'D' = ||Delta u||, 'P' = ||P Delta u||.
Usage:
  python3 gsc_cert.py DIR N J est  m-spec [variant] [pairing]          float bisection (NOT a proof)
  python3 gsc_cert.py DIR N J cert m-spec [variant] [pairing] [delta]  certify lam = est - delta per m
  m-spec: 'a,b,c' or 'a:b' or 'a:b:step'
"""
import sys, os, glob, math, time
import numpy as np
from scipy.linalg import cholesky, solve_triangular, LinAlgError

U = 2.0**-53
def gam(n): return n*U/(1-n*U)
INF = 1 + 1e-10       # inflation covering rounding in the (nonnegative) bound computations themselves
def ab(n0): return 1/math.sqrt((2*n0+1)*(2*n0+3)) + 1/math.sqrt((2*n0-1)*(2*n0+1))
def p4(x): return 4.0**np.round(np.log(x)/np.log(4.0))

def ntd_form(m, R=100.0):
    """2x2 form E(f1, f2) = ||grad q||^2/2pi (q harmonic, q'(1) = i m f1, q'(R) = i m f2/R), f = L phi = -omega."""
    if m == 0: return np.zeros((2, 2))
    import mpmath as mp
    mp.mp.dps = 50
    def E(g1, g2):
        rho = mp.mpf(R)**(-m)
        A = (R*g2 - rho*g1)/(m*(1-rho**2)); B = A*rho**2 - rho*g1/m
        qR = A + B; q1 = 2*A*rho - g1/m
        return mp.re(mp.conj(qR)*R*g2 - mp.conj(q1)*g1)
    I = mp.mpc(0, 1)
    e11 = E(I*m, 0); e22 = E(0, I*m/R); e12 = (E(I*m, I*m/R) - e11 - e22)/2
    return np.array([[float(e11), float(e12)], [float(e12), float(e22)]])

class Layout:
    def __init__(self, d, N, J):
        fs = sorted(glob.glob(os.path.join(d, 'elem_*_N%d_J%d.npz' % (N, J))))
        byE = {}
        for f in fs:
            z = np.load(f); byE[int(z['E'])] = {k: z[k] for k in z.files}
        assert sorted(byE) == list(range(29)), sorted(byE)
        self.el = [byE[e] for e in range(29)]
        self.ne = 29
        self.eta = max(float(z['eta']) for z in self.el)
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
        from gal_basis import RadialBasis
        self.hnode = RadialBasis.from_layout('doc80').hnode

    # ---------------- dof structure ----------------
    def dofs(self, m, variant, basis):
        ne = self.ne; present = {}
        for i in range(ne+1):
            for q in range(3):
                if i == 0 and q < 2: continue
                if i == ne and variant == 'core' and not (m == 0 and q == 0): continue
                present[(i, q)] = True
        if basis == 'U': assert (ne, 0) in present, 'U basis needs the r=100 value dof'
        nodemap = {}; g = 0
        for key in sorted(present):
            nodemap[key] = g; g += 1
        self.nn = g; self.nodemap = nodemap
        self.loc = []
        for e, z in enumerate(self.el):
            K = int(z['K']); p = int(z['p'])
            slots = []; inc = []            # nodal slots: ('H', local idx 0..5) or ('ONE',); inc = list of global ids
            for bidx in range(6):
                side, q = divmod(bidx, 3)
                if basis == 'U' and q == 0:
                    if side == 0:
                        ids = [nodemap[(i, 0)] for i in range(1, e+1) if (i, 0) in nodemap]
                        if ids: slots.append(('ONE',)); inc.append(ids)
                    else:
                        if (e+1, 0) in nodemap: slots.append(('H', bidx)); inc.append([nodemap[(e+1, 0)]])
                    continue
                if (e+side, q) in nodemap:
                    slots.append(('H', bidx)); inc.append([nodemap[(e+side, q)]])
            itr = list(range(K-5)); gi = []
            for n in itr:
                gi.append(g); g += 1
            isJb = np.array([n <= p-6 for n in itr])
            self.loc.append(dict(slots=slots, inc=inc, gint=np.array(gi), isJb=isJb))
        self.n = g

    def elem(self, e, m):
        """float local matrix over [nodal slots | interior bubbles] + entrywise error; C likewise."""
        z = self.el[e]; lo = self.loc[e]
        m2 = float(m*m); pw = [1.0, m2, m2*m2, m2*m2*m2]
        def comb(key):
            mid = sum(pw[k]*z[key % k] for k in range(4))
            err = sum(pw[k]*(z[(key + '_rad') % k] + gam(8)*np.abs(z[key % k])) for k in range(4))*INF
            return mid, err
        A, eA = comb('A%d'); C, eC = comb('C%d')
        O, eO = comb('O%d'); OC, eOC = comb('OC%d')
        OO = sum(pw[k]*float(z['OO%d' % k]) for k in range(4))
        eOO = sum(pw[k]*(float(z['OO%d_rad' % k]) + gam(8)*abs(float(z['OO%d' % k]))) for k in range(4))*INF
        # local index list in X-basis: 'ONE' -> special
        idx = []
        for s in lo['slots']: idx.append(-1 if s[0] == 'ONE' else s[1])
        idx += [6+n for n in range(len(lo['gint']))]
        n = len(idx); Al = np.zeros((n, n)); El = np.zeros((n, n)); Cl = np.zeros((n, C.shape[1])); ECl = np.zeros_like(Cl)
        for a, ia in enumerate(idx):
            Cl[a] = OC if ia < 0 else C[ia]; ECl[a] = eOC if ia < 0 else eC[ia]
            for b, ib in enumerate(idx):
                if ia < 0 and ib < 0: Al[a, b] = OO; El[a, b] = eOO
                elif ia < 0: Al[a, b] = O[ib]; El[a, b] = eO[ib]
                elif ib < 0: Al[a, b] = O[ia]; El[a, b] = eO[ia]
                else: Al[a, b] = A[ia, ib]; El[a, b] = eA[ia, ib]
        return Al, El, Cl, ECl

    def Kfac(self, e, m):
        z = self.el[e]; K = int(z['K']); h = float(z['h']); g1 = float(z['gam_m1_lo']); eta = float(z['eta'])
        t2 = ab(K-2); t1 = t2*ab(K-3); t0 = t1*ab(K-4)
        eps = (t2/g1 + (1+m*m)*t1/g1**2 + 2*m*m*t0/g1**3)*INF
        if eps >= 1: return None, eps
        return INF/((1-eta)*h**-4*g1*(1-eps)**2)*INF, eps

    def build(self, m, variant='core', pairing='D', withR=True, basis='N'):
        self.dofs(m, variant, basis)
        items = []; epsmax = 0.0
        diagN = np.zeros(self.nn)
        for e, z in enumerate(self.el):
            A, eA, C, eC = self.elem(e, m)
            K = int(z['K']); Jt = int(z['J'])
            nvec = np.arange(K-5, K+Jt+1); Wt = (2*nvec+7)/2.0
            if withR:
                Kf, eps = self.Kfac(e, m); epsmax = max(epsmax, eps)
                if Kf is None: raise RuntimeError('eps >= 1 at e=%d m=%d' % (e, m))
                R = Kf*(C*Wt) @ C.T; aC = np.abs(C)
                eR = Kf*((aC*Wt) @ eC.T + (eC*Wt) @ aC.T + (eC*Wt) @ eC.T + gam(len(nvec)+4)*(aC*Wt) @ aC.T)*INF
            else:
                R = np.zeros_like(A); eR = np.zeros_like(A)
            lo = self.loc[e]; ns = len(lo['slots'])
            P = np.zeros((ns, self.nn))
            for s, ids in enumerate(lo['inc']): P[s, ids] = 1.0
            diagN += np.diag(P.T @ A[:ns, :ns] @ P)
            items.append(dict(A=A, eA=eA, R=R, eR=eR, P=P, ns=ns, isJ=np.concatenate([np.ones(ns, bool), lo['isJb']])))
        assert np.all(diagN > 0), diagN
        self.sN = p4(diagN)
        for it in items:
            d = np.diag(it['A'])[it['ns']:]; assert np.all(d > 0)
            it['sI'] = p4(d)
            dn = np.diag(it['A'])[:it['ns']]
            # local nodal slot scale: the global scale if one-to-one, else own diag (or the max global scale)
            ts = np.empty(it['ns'])
            for s in range(it['ns']):
                gids = np.where(it['P'][s] != 0)[0]
                ts[s] = self.sN[gids[0]] if len(gids) == 1 else min(self.sN[gids].min(), p4(dn[s]) if dn[s] > 0 else np.inf)   # |Phat| <= 1
            it['sL'] = ts
            it['Phat'] = it['P']*np.sqrt(ts)[:, None]/np.sqrt(self.sN)[None, :]     # powers of 2: exact
        self.P = None
        if pairing == 'P' and m > 0:
            E2 = ntd_form(m); vec = {}
            if (0, 2) in self.nodemap: vec[self.nodemap[(0, 2)]] = np.array([self.hnode[0]**-2, 0.0])
            i = self.ne; Rr = 100.0
            for q in range(3):
                if (i, q) in self.nodemap:
                    dq = [0.0, 0.0, 0.0]; dq[q] = self.hnode[i]**-q
                    vec[self.nodemap[(i, q)]] = np.array([0.0, dq[2] + dq[1]/Rr - m*m*dq[0]/Rr**2])
            self.P = (E2, vec)
        self.epsmax = epsmax
        return items

def chol_ok(M):
    try:
        L = cholesky(M, lower=True, check_finite=True)
    except (LinAlgError, ValueError):
        return None
    if not np.all(np.isfinite(L)) or np.any(np.diag(L) <= 0): return None
    return L

def assemble_mats(lay, items, lam):
    out = []
    for it in items:
        mJ = np.outer(it['isJ'], it['isJ']).astype(float)
        A = it['A']; M = A - it['R'] - lam*(mJ*A)
        E = (np.abs(1 - lam*mJ)*it['eA'] + it['eR'] + gam(3)*(np.abs(A)*(1+lam) + np.abs(it['R'])))*INF
        sc = 1/np.sqrt(np.concatenate([it['sL'], it['sI']])); S = np.outer(sc, sc)
        out.append((M*S, E*S, it['ns'], it['Phat']))
    return out

def pairing_correction(lay, lam):
    if lay.P is None: return None
    E2, vec = lay.P
    idx = np.array(sorted(vec)); F = np.array([vec[i] for i in idx])/np.sqrt(lay.sN[idx])[:, None]
    return idx, -(1-lam)*F @ E2 @ F.T

def psd_test(lay, mats, sigma=0.0, rigorous=False, extra=None):
    nn = lay.nn; N = np.zeros((nn, nn)); dN = np.zeros((nn, nn)); dmax = 0.0; G = np.zeros((nn, nn))
    for (M, E, ns, Ph) in mats:
        nod = np.arange(ns); itr = np.arange(ns, M.shape[0])
        B = M[np.ix_(itr, itr)] - sigma*np.eye(len(itr))
        L = chol_ok(B)
        if L is None: return (False, 'interior chol fail') if rigorous else False
        W = solve_triangular(L, M[np.ix_(itr, nod)], lower=True)
        S = M[np.ix_(nod, nod)] - W.T @ W
        N += Ph.T @ S @ Ph
        if rigorous:
            k = len(itr); aL = np.abs(L); aW = np.abs(W); aP = np.abs(Ph)
            Dii = E[np.ix_(itr, itr)] + U*np.diag(np.abs(np.diag(B))) + gam(k+1)*(aL @ aL.T)
            Din = E[np.ix_(itr, nod)] + gam(k)*(aL @ aW)
            Dnn = E[np.ix_(nod, nod)]
            fro = math.sqrt(np.sum(Dii**2) + 2*np.sum(Din**2) + np.sum(Dnn**2))*INF
            dmax = max(dmax, fro)
            dS = gam(k+2)*(np.abs(M[np.ix_(nod, nod)]) + aW.T @ aW)*INF
            dN += aP.T @ dS @ aP + gam(ns+2+lay.ne+1)*(aP.T @ np.abs(S) @ aP)*INF   # scatter + 29-term accumulation
            G += aP.T @ aP
    if extra is not None:
        idx, Mc = extra
        N[np.ix_(idx, idx)] += Mc
        if rigorous: dN[np.ix_(idx, idx)] += (1e-30 + gam(6))*np.abs(Mc)*10
    if not rigorous:
        return chol_ok(N - sigma*np.eye(nn)) is not None
    lamG = max(1.0, float(np.max(np.sum(G, axis=1))))*INF      # lambda_max(sum Q_e^T Q_e) (Gershgorin)
    need = dmax*lamG*INF
    if not need <= sigma: return False, 'sigma %.3e < need %.3e' % (sigma, need)
    errN = math.sqrt(np.sum(dN**2))*INF + 2*U*math.sqrt(np.sum(N**2))
    for tau in (2*errN + 1e-15, 10*errN + 1e-13, 100*errN + 1e-12):
        Bn = N - (sigma+tau)*np.eye(nn)
        Ln = chol_ok(Bn)
        if Ln is None: continue
        aL = np.abs(Ln)
        dch = math.sqrt(np.sum((gam(nn+1)*(aL @ aL.T))**2) + np.sum((U*np.abs(np.diag(Bn)))**2))*INF
        if tau >= errN + dch:
            return True, 'sig=%.1e dmax=%.1e lamG=%.0f errN=%.1e tau=%.1e' % (sigma, dmax, lamG, errN, tau)
    return False, 'nodal fail errN=%.2e' % errN

def pick_basis(m, variant):
    return 'U' if (m == 0) else 'N'

def estimate(lay, m, variant='core', pairing='D', withR=True, tol=1e-5, basis=None):
    items = lay.build(m, variant, pairing, withR, basis or pick_basis(m, variant))
    lo, hi = 0.0, 1.0
    while hi - lo > tol:
        mid = (lo+hi)/2
        ok = psd_test(lay, assemble_mats(lay, items, mid), extra=pairing_correction(lay, mid))
        lo, hi = (mid, hi) if ok else (lo, mid)
    return lo, lay.epsmax

def certify(lay, m, lam, variant='core', pairing='D', basis=None):
    items = lay.build(m, variant, pairing, True, basis or pick_basis(m, variant))
    mats = assemble_mats(lay, items, lam); ex = pairing_correction(lay, lam)
    sig = 1e-13; info = None
    for _ in range(4):
        ok, info = psd_test(lay, mats, sigma=sig, rigorous=True, extra=ex)
        if ok: return True, info
        if info.startswith('sigma'):
            sig = float(info.split('need ')[1])*3; continue
        break
    return False, info

def parse_m(s):
    if ':' in s:
        v = [int(x) for x in s.split(':')]
        return list(range(v[0], v[1]+1, v[2] if len(v) > 2 else 1))
    return [int(x) for x in s.split(',')]

if __name__ == '__main__':
    d, N, J, mode = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    ms = parse_m(sys.argv[5])
    variant = sys.argv[6] if len(sys.argv) > 6 else 'core'
    pairing = sys.argv[7] if len(sys.argv) > 7 else 'D'
    lay = Layout(d, N, J)
    fac = (1-lay.eta)/(1+lay.eta)
    print('# gsc_cert %s N=%d J=%d variant=%s pairing=%s eta=%.1e  K_e=%s' %
          (mode, N, J, variant, pairing, lay.eta, [int(z['K']) for z in lay.el]), flush=True)
    t0 = time.time(); rows = []
    for m in ms:
        if mode == 'est':
            lam, eps = estimate(lay, m, variant, pairing)
            lam0, _ = estimate(lay, m, variant, pairing, withR=False)
            print('m=%4d  lam_R=%.5f  lam_TN=%.5f  eps_max=%.3f  n=%d  (%.0f s)' % (m, lam, lam0, eps, lay.n, time.time()-t0), flush=True)
            rows.append((m, lam, lam0))
        else:
            delta = float(sys.argv[8]) if len(sys.argv) > 8 else 3e-4
            lam, eps = estimate(lay, m, variant, pairing, tol=2e-5)
            lc = math.floor((lam - delta)*1e4)/1e4
            ok, info = certify(lay, m, lc, variant, pairing)
            s2 = lc*fac if ok else float('nan')
            print('m=%4d  est=%.5f  cert_lam=%.4f  %s  sin2>=%.6f  eps=%.3f  [%s]  (%.0f s)'
                  % (m, lam, lc, 'CERT' if ok else 'FAIL', s2, eps, info, time.time()-t0), flush=True)
            rows.append((m, lam, lc, bool(ok), s2))
    if mode == 'cert':
        good = [r for r in rows if r[3]]; bad = [r[0] for r in rows if not r[3]]
        mn = min(good, key=lambda r: r[4]) if good else None
        print('# RESULT m in %s..%s (%d modes): certified %d, failures %s; min certified sin2 >= %.6f at m=%s  (%.0f s)'
              % (ms[0], ms[-1], len(rows), len(good), bad, mn[4] if mn else float('nan'), mn[0] if mn else None, time.time()-t0))
