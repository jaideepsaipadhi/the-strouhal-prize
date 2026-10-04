"""midk211.py -- doc 211: per-element (localised) remainder constants for Lemma 210' on the mid-k band bottom.
For the frozen Dirichlet-Stokes adjoint field z_S = R_S^* C^* w (w = ring-output dual, exact per azimuthal mode m) computes
   N0    = sup_w ||z_S||                (unweighted, check vs 210)
   N1    = sup_w ||grad z_S||           (unweighted, check vs 210)
   Ng    = sup_w ||g(r) z_S||           g(r)  = certified per-cell sup_{tau,theta}|grad U|_op   (gs_sup_pol_k16.json)
   NU    = sup_w || U(r) |grad z_S| ||  U(r)  = certified per-cell sup_{tau,theta}|U|          (usup209_pol_k16_1_100.json)
and the per-element split ||z_S||_e of the top singular vector of Ng.  m = 0 in the FREE-FLUX gauge 0F (psi(1)=0, flux free,
velocity form, no pressure) and in 0Z (clamped, for comparison); m >= 1 psi form (gauge-free).  FD in x = log r as frozen210.py
(same discretisation, same output norm).  FLOAT (IND).  Weights on r > 100 (exterior, R = 1000): NOT certified -- set by env
FARG, FARU (default g_f = 8.2634, U_inf = 1.3895, pessimistic stand-ins).
usage: [R= RCP= RC= OM= NULIM=1 GSJ= USJ=] python3 midk211.py hx mlist k1 k2 ...     (mlist e.g. 0F,0Z,1,2,3)"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.linalg as la, sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
nu = 2/65; Om = float(os.environ.get('OM', 0.4355))
R = float(os.environ.get('R', 100)); RCP = float(os.environ.get('RCP', 37)); RC = float(os.environ.get('RC', 50))
FARG = float(os.environ.get('FARG', 8.2634)); FARU = float(os.environ.get('FARU', 1.3895)); NULIM = os.environ.get('NULIM') == '1'
hx = float(sys.argv[1]); ms = sys.argv[2].split(','); ks = [float(v) for v in sys.argv[3:]]
n = int(round(np.log(R)/hx)); h = np.log(R)/n; x = h*np.arange(n+1); r = np.exp(x); E = np.exp(-2*x)
t = np.clip((x-np.log(RCP))/np.log(RC/RCP), 0, 1); cut = 1-((3*t*t-2*t**3) if os.environ.get('CUT','5')=='3' else (10*t**3-15*t**4+6*t**5))
ni = n-1; I = np.arange(1, n)
# ---- certified per-cell weights -> nodes (max over cells meeting [r e^{-h}, r e^{h}])
GSJ = os.environ.get('GSJ', 'gs_sup_pol_k16.json'); USJ = os.environ.get('USJ', 'usup209_pol_k16_1_100.json')   # POD: s2_k16 files
gc = json.load(open(os.path.join(HERE, GSJ)))['cells']
uc = json.load(open(os.path.join(HERE, USJ)))['cells']
def nodew(cells, key, far):
    c0 = np.array([c['r0'] for c in cells]); c1 = np.array([c['r1'] for c in cells]); v = np.array([c[key] for c in cells])
    o = np.argsort(c0); c0, c1, v = c0[o], c1[o], v[o]
    w = np.empty(n+1)
    for j, rj in enumerate(r):
        lo, hi = rj*np.exp(-1.01*h), rj*np.exp(1.01*h)
        if hi > c1.max(): w[j] = max(far, v[c1 > lo].max() if (c1 > lo).any() else 0); continue
        sel = (c1 > lo) & (c0 < hi); w[j] = v[sel].max()
    return w
gw = nodew(gc, 'Gfull', FARG); Uw = nodew(uc, 'Uinf_G', FARU)
# U = 0 on r = 1 and |d_r U| <= |grad U|_op  =>  |U(r)| <= int_1^r g  (g piecewise-constant node majorant, left-shifted to be safe)
gint = np.r_[0, np.cumsum(np.maximum(gw[1:], gw[:-1])*np.diff(r))]; Uw = np.minimum(Uw, gint)
EL = [(e['a'], e['b']) for e in json.load(open(os.path.join(HERE, GSJ)))['elements']]
def A2(m):
    rows = np.r_[I, I, I]-1; cols = np.r_[I-1, I, I+1]
    vals = np.r_[-np.ones(ni), (2+m*m*h*h)*np.ones(ni), -np.ones(ni)]/h**2
    return sp.csr_matrix((vals, (rows, cols)), shape=(ni, n+1))
Pint = sp.eye(n+1, format='csr')[:, 1:n]
def Lfull(m, lam):
    A = A2(m); Om_ = sp.diags(np.r_[0, E[1:n], 0])@Pint@A
    return lam*A+nu*A@Om_
rowsS = np.where((r[1:n] > RCP*np.exp(-3*h)) & (r[1:n] < RC*np.exp(3*h)))[0]
def adjoint(ms_, k):
    """returns (Y, Ws): Y = adjoint field on interior nodes (psi-form: stream fn zeta; 0F: r^2 z_theta), Ws = sqrt output norm"""
    free = (ms_ == '0F'); m = int(ms_.rstrip('FZ')); lam = 1j*Om*k; A = A2(m)
    Ad = (A@Pint).tocsc(); L = Lfull(m, lam); Cc = sp.diags(cut)
    Cm = (L@Cc-sp.diags(cut[1:n])@L).tocsr()[rowsS]
    if not free:
        rows = []; cols = []; vals = []
        for j in range(n+1):
            for (jj, c) in ((j-1, -1/h**2), (j, 2/h**2+m*m), (j+1, -1/h**2)):
                if jj == -1: jj = 1
                if jj == n+1: jj = n-1
                if 1 <= jj <= n-1: rows.append(j); cols.append(jj-1); vals.append(c*E[j])
        W = sp.csr_matrix((vals, (rows, cols)), shape=(n+1, ni))
        M = (lam*(A@Pint)+nu*(A@W)).tocsc(); lu = sla.splu(M)
        Y = lu.solve((Pint.T@Cm.conj().T).toarray(), trans='H')
    else:
        nus = 0.0 if NULIM else nu                 # NULIM: k -> infinity limit (no Stokes layer; nu-part of C is O(1/k))
        d = lam+nus*E[1:n]*(2/h**2+1); o = -nus*E[1:n]/h**2
        U = sp.diags([o[1:], d, o[:-1]], [-1, 0, 1], format='csc'); lu = sla.splu(U)
        wmid = np.exp(x[1:n])*h
        g = (Cm.conj().T).toarray(); tail = np.cumsum(g[::-1], axis=0)[::-1]
        Y = lu.solve(wmid[:, None]*tail[2:n+1], trans='H')
    Wf = sla.splu(Ad).solve(np.eye(ni)[:, rowsS])[rowsS]
    Ws = la.sqrtm((Wf+Wf.conj().T)/2)
    return Y, Ws, free, m
Dfw = sp.diags([-np.ones(n), np.ones(n)], [0, 1], shape=(n, n+1))/h      # forward diff on full nodes -> midpoints
def full(Y): Z = np.zeros((n+1, Y.shape[1]), complex); Z[1:n] = Y; return Z
def gram(F, wts):    # F: (npts x nS) linear field values, wts >=0 -> top eigval of F^H diag(wts) F, and top vector
    Gm = F.conj().T@(wts[:, None]*F); Gm = (Gm+Gm.conj().T)/2; ev, V = np.linalg.eigh(Gm); return ev[-1], V[:, -1]
def run(ms_, k):
    Y, Ws, free, m = adjoint(ms_, k); Z = full(Y)@Ws              # linear in w (unit-norm dual vectors)
    rm = np.sqrt(r[1:]*r[:-1]); gm = np.maximum(gw[1:], gw[:-1]); Um = np.maximum(Uw[1:], Uw[:-1])
    ctr = np.ones(n+1); ctr[0] = ctr[-1] = 0.5
    out = {}
    if free:
        z = Z/r[:, None]**2; zx = Dfw@z; zm = (z[1:]+z[:-1])/2
        F0 = r[:, None]*z                                                   # ||z||^2 = sum |r z|^2 (trapz)
        out['N0'] = np.sqrt(gram(F0, ctr)[0]); ev, v = gram(F0, ctr*gw**2); out['Ng'] = np.sqrt(ev)
        fv = F0@v; dens = ctr*gw**2*np.abs(fv)**2; xr = r
        G1 = np.vstack([zx, zm]); w1 = np.r_[np.ones(n), np.ones(n)]
        out['N1'] = np.sqrt(gram(G1, w1)[0]); out['NU'] = np.sqrt(gram(G1, np.r_[Um**2, Um**2])[0])
    else:
        zx = Dfw@Z; zm = (Z[1:]+Z[:-1])/2
        G0 = np.vstack([zx, m*zm]); out['N0'] = np.sqrt(gram(G0, np.ones(2*n))[0])
        ev, v = gram(G0, np.r_[gm**2, gm**2]); out['Ng'] = np.sqrt(ev)
        fv = G0@v; dens = np.r_[gm**2, gm**2]*np.abs(fv)**2; dens = dens[:n]+dens[n:]; xr = rm
        zxx = np.zeros_like(Z); zxx[1:n] = (Z[2:]-2*Z[1:n]+Z[:n-1])/h**2; zxx[0] = 2*Z[1]/h**2; zxx[n] = 2*Z[n-1]/h**2
        zxn = np.zeros_like(Z); zxn[1:n] = (Z[2:]-Z[:n-1])/(2*h)
        e1 = np.exp(-x)[:, None]
        G1 = np.vstack([e1*m*(zxn-Z), e1*(zxx-zxn), e1*(zxn-m*m*Z), e1*m*(zxn-Z)])
        out['N1'] = np.sqrt(gram(G1, np.tile(ctr, 4))[0]); out['NU'] = np.sqrt(gram(G1, np.tile(ctr*Uw**2, 4))[0])
        # check: ||grad z|| = ||omega|| for clamped z (omega = e^{-2x}A2 zeta; ||omega||^2 = sum e^{-2x}|A2 zeta|^2 r^2... )
        om = -(zxx - m*m*Z)*np.exp(-x)[:, None]; out['N1om'] = np.sqrt(gram(om, ctr)[0])
    # per-element split of the Ng-top vector: sum over element of weighted density / total
    tot = dens.sum(); el = []
    for (a, b) in EL:
        s = dens[(xr >= a) & (xr < b)].sum(); el.append(s/tot)
    far = dens[xr >= 100].sum()/tot
    out['el'] = el; out['far'] = far
    return out
if __name__ == '__main__':
    for k in ks:
        for mm in ms:
            o = run(mm, k)
            top = sorted(range(len(o['el'])), key=lambda i: -o['el'][i])[:3]
            print(f"k={k:g} m={mm:>3} N0={o['N0']:.4f} N1={o['N1']:.4f}" + (f" (N1om {o['N1om']:.4f})" if 'N1om' in o else '') +
                  f" Ng={o['Ng']:.4f} NU={o['NU']:.4f} | Ng^2 share: " + ' '.join(f"e{i+1}:{o['el'][i]:.3f}" for i in top) +
                  f" r>100:{o['far']:.3f}", flush=True)
