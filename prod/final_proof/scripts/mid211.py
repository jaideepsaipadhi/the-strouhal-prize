"""mid211.py -- doc 211: localised (per-radius) frozen-Stokes constants for Lemma 211 (band bottom of items 9/11).
Same discretisation and conventions as frozen210.py (FD in x = log r, weak vorticity rows, output = ring commutator rows in the
Ad^{-1} (H^-1-vorticity = L^2_sigma-dual) norm).  Works on the ADJOINT field z_S = R_S^* C^* w (columns of Y), so any radial
weight can be applied:
   N0   = sup_w ||z_S||,           N0g = sup_w ||g(r) z_S||         (g(r) = certified per-cell sup_{tau,theta}|grad U|_op, gs_sup)
   N1   = sup_w ||grad z_S||,      N1U = sup_w ||U(r) |grad z_S| || (U(r) = certified per-cell sup_{tau,theta}|U|, usup209)
   yS   = frozen core->ring coupling (as frozen210; data class DATA=core, or 'F' free-flux data for 0F)
Modes: 0F (m=0 free flux, psi(1)=0; u_theta formulation, no pressure), 0Z (clamped zero-flux), m>=1.
Output norm for 0F: 'D' test phi(R)=0 (as 210), 'N' test phi(R) free (flux field admissible) -- env OUT=D|N.
r > 100 (exterior runs): weights U = 1.3895, g = 8.2634 (placeholder, NOT certified there); ext uses the L_w weights (EXT).   FLOAT (IND).
usage: python3 mid211.py hx mlist k1 k2 ...    env R RB RCP RC OUT"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.linalg as la, sys, os, json
nu = 2/65; Om = float(os.environ.get('OM', 0.4355))
R = float(os.environ.get('R', 100)); RB = float(os.environ.get('RB', 34.7)); RCP = float(os.environ.get('RCP', 37)); RC = float(os.environ.get('RC', 50))
OUT = os.environ.get('OUT', 'D'); RA = float(os.environ.get('RA', 28.9)); EXT = R > 150
HERE = os.path.dirname(os.path.abspath(__file__))
gc = json.load(open(HERE + '/gs_sup_pol_k16.json'))['cells']; uc = json.load(open(HERE + '/usup209_pol_k16_1_100.json'))['cells']
def cellw(rr, cells, key, far):
    a = np.array([c['r0'] for c in cells]); b = np.array([c['r1'] for c in cells]); v = np.array([c[key] for c in cells])
    i1 = np.searchsorted(b, rr*(1-1e-12)); i0 = np.clip(np.searchsorted(a, rr*(1+1e-12), 'right')-1, 0, len(a)-1)
    i1 = np.clip(i1, 0, len(a)-1); out = np.maximum(v[i0], v[i1])       # node on a cell boundary takes the larger
    return np.where(rr > b[-1]*(1+1e-12), far, out)
def uweight(rr):
    """rigorous: |U(r,.)| <= min(cell sup (usup209 grid bd), int_1^r g(s) ds)  (U = 0 at r = 1, |d_r U| <= |grad U|_op)"""
    a = np.array([c['r0'] for c in gc]); b = np.array([c['r1'] for c in gc]); v = np.array([c['Gfull'] for c in gc])
    cum = np.r_[0, np.cumsum(v*(b-a))]; j = np.clip(np.searchsorted(b, rr), 0, len(a)-1)
    ig = cum[j] + v[j]*np.clip(rr-a[j], 0, None); ig = np.where(rr > b[-1], np.inf, ig)
    return np.minimum(cellw(rr, uc, 'Uinf_G', 1.3895), ig)
def setup(hx):
    n = int(round(np.log(R)/hx)); h = np.log(R)/n; x = h*np.arange(n+1); r = np.exp(x)
    return n, h, x, r
def run(hx, ms_, k):
    n, h, x, r = setup(hx); E = np.exp(-2*x); ni = n-1; I = np.arange(1, n)
    t = np.clip((x-np.log(RCP))/np.log(RC/RCP), 0, 1); cut = 1-(3*t*t-2*t**3)
    rm = np.exp(x[:-1]+h/2)
    gw = cellw(r, gc, 'Gfull', 8.2634); uw = uweight(r)
    gm = cellw(rm, gc, 'Gfull', 8.2634); um = uweight(rm)
    if EXT:   # x-block operator L_w = e1 + chi_w (U - e1), chi_w = log-smoothstep on [RA, RB] (112): |L_w| <= max(1,|U|),
              # |grad L_w| <= chi_w |grad U| + |chi_w'| (1 + U_inf);  = e1 (|.| = 1, grad = 0) for r < RA
        RBw = float(os.environ.get('RBW', 34.7)); X1w = 1.5/(RA*np.log(RBw/RA))
        def wfix(rr, uu, gg):
            uu = np.where(rr < RA, 1.0, np.maximum(1.0, uu)); gg = np.where(rr < RA, 0.0, np.where(rr <= RBw, gg + X1w*(1 + 1.3895), gg))
            return uu, gg
        uw, gw = wfix(r, cellw(r, uc, 'Uinf_G', 1.3895), gw); um, gm = wfix(rm, cellw(rm, uc, 'Uinf_G', 1.3895), gm)
    free = ms_.startswith('0F'); m = int(ms_.rstrip('FZ'))
    lam = 1j*Om*k
    def A2(mm):
        rows = np.r_[I, I, I]-1; cols = np.r_[I-1, I, I+1]
        vals = np.r_[-np.ones(ni), (2+mm*mm*h*h)*np.ones(ni), -np.ones(ni)]/h**2
        return sp.csr_matrix((vals, (rows, cols)), shape=(ni, n+1))
    Pint = sp.eye(n+1, format='csr')[:, 1:n]; A = A2(m)
    L = lam*A + nu*A@sp.diags(np.r_[0, E[1:n], 0])@Pint@A
    Cm = (L@sp.diags(cut) - sp.diags(cut[1:n])@L).tocsr()
    rowsS = np.where((r[1:n] > RCP*np.exp(-3*h)) & (r[1:n] < RC*np.exp(3*h)))[0]; Cm = Cm[rowsS]
    Ad = (A@Pint).tocsc()
    # output weight
    if free and OUT == 'N':    # phi(1)=0, phi(R) free: Neumann row at node n
        e = np.ones(n); D1 = sp.diags([e, -e[1:]], [0, -1], shape=(n, n))/h; An = (D1.T@D1).tocsc()   # nodes 1..n
        Wf = sla.splu(An).solve(np.eye(n)[:, rowsS])[rowsS]
    else:
        Wf = sla.splu(Ad).solve(np.eye(ni)[:, rowsS])[rowsS]
    Ws = la.sqrtm((Wf+Wf.conj().T)/2)
    res = {}
    if not free:
        rows = []; cols = []; vals = []
        for j in range(n+1):
            for (jj, c) in ((j-1, -1/h**2), (j, 2/h**2+m*m), (j+1, -1/h**2)):
                if jj == -1: jj = 1
                if jj == n+1: jj = n-1
                if 1 <= jj <= n-1: rows.append(j); cols.append(jj-1); vals.append(c*E[j])
        W = sp.csr_matrix((vals, (rows, cols)), shape=(n+1, ni))
        M = (lam*Ad + nu*(A@W)).tocsc(); lu = sla.splu(M)
        rhs = (Pint.T@Cm.conj().T).toarray()
        if os.environ.get('ADJ', 'P') == 'P':    # continuum adjoint R_S(lam)^* = R_S(conj lam) (Stokes self-adjoint), clamped ghost scheme
            Y = sla.splu((np.conj(lam)*Ad + nu*(A@W)).tocsc()).solve(rhs)
        else:                                    # exact discrete adjoint (not clamped at the walls: ghost-scheme adjoint)
            Y = lu.solve(rhs, trans='H')
        Z = np.vstack([np.zeros((1, Y.shape[1])), Y, np.zeros((1, Y.shape[1]))])   # zeta=0 at walls
        dZ = np.diff(Z, axis=0)/h
        def gram(Q): Hm = Ws@Q@Ws; return np.sqrt(max(np.linalg.eigvalsh((Hm+Hm.conj().T)/2)[-1], 0))
        # ||z||^2 = int |zeta_x|^2 + m^2|zeta|^2 dx   (frozen210 convention: sum, no h)
        def q0(wn, wm):
            Q = (dZ*(wm[:, None]**2)).conj().T@dZ + m*m*(Z*(wn[:, None]**2)).conj().T@Z; return Q
        # Hessian |grad z|^2 r dr = e^{-2x}[|zxx - zx|^2 + 2m^2|zx - z|^2 + |zx - m^2 z|^2] dx ; clamped ghost zeta_{-1}=zeta_1
        Zg = np.vstack([Z[1:2], Z, Z[-2:-1]])
        zx = (Zg[2:]-Zg[:-2])/(2*h); zxx = (Zg[2:]-2*Zg[1:-1]+Zg[:-2])/h**2
        def q1(w):
            ww = (w**2*E)[:, None]
            P1 = zxx-zx; P2 = zx-Z; P3 = zx-m*m*Z
            return ((P1*ww).conj().T@P1 + 2*m*m*(P2*ww).conj().T@P2 + (P3*ww).conj().T@P3)
        one = np.ones(n+1)
        res['N0'] = gram(q0(one, np.ones(n))); res['N0g'] = gram(q0(gw, gm))
        res['N1'] = gram((Ad@Y).conj().T@(sp.diags(E[1:n])@(Ad@Y))); res['N1h'] = gram(q1(one)); res['N1U'] = gram(q1(uw))
        # y_S (core data psi_f in H^1_0(1,RB), norm ||grad psi|| ; ext data r in [RA, R e^-.05])
        dm = (r[1:n] < RB) if not EXT else ((r[1:n] > RA) & (r[1:n] < R*np.exp(-0.05))); dmi = np.where(dm)[0]
        V = (Ad[:, dmi]).conj().T@Y; Kd = Ad[dmi][:, dmi].tocsc(); KL = sla.splu(Kd)
        KV = KL.solve(V.real) + 1j*KL.solve(V.imag); res['yS'] = gram(V.conj().T@KV)
    else:
        d = lam+nu*E[1:n]*(2/h**2+1); o = -nu*E[1:n]/h**2
        U = sp.diags([o[1:], d, o[:-1]], [-1, 0, 1], format='csc'); lu = sla.splu(U)
        g = (Cm.conj().T).toarray(); tail = np.cumsum(g[::-1], axis=0)[::-1]
        CH = (np.exp(x[1:n])*h)[:, None]*tail[2:n+1]
        Y = lu.solve(CH, trans='H')                                        # pairs with f_theta: sum conj(Y) f
        # z_i = Y_i / (r_i^2 h) (L2(r dr) Riesz rep.);  convention (no h): ||z||^2 <-> sum r^2 |Y/r^2|^2 = sum |Y|^2/r^2
        rr = r[1:n]; Zt = Y/rr[:, None]**2
        Zf = np.vstack([np.zeros((1, Y.shape[1])), Zt, np.zeros((1, Y.shape[1]))])   # u_theta = 0 at both walls (no slip)
        dZ = np.diff(Zf, axis=0)/h
        def gram(Q): Hm = Ws@Q@Ws; return np.sqrt(max(np.linalg.eigvalsh((Hm+Hm.conj().T)/2)[-1], 0))
        R2 = (r**2)[:, None]
        if os.environ.get('DUMP'):
            Hm=Ws@((Zf*R2).conj().T@Zf)@Ws; ev,vv=np.linalg.eigh((Hm+Hm.conj().T)/2); zz=Zf@(Ws@vv[:,-1]); np.save(os.environ['DUMP'],np.c_[r,np.abs(zz)])
        res['N0'] = gram((Zf*R2).conj().T@Zf); res['N0g'] = gram((Zf*R2*gw[:, None]**2).conj().T@Zf)
        # |grad z|^2 = |z_r|^2 + |z/r|^2 ;  int (.) r dr = int (|z_x|^2 + |z|^2) dx, with z = r * Zt?  (z_theta itself = Zt*? )
        # Zt is z_theta (Riesz rep. w.r.t. r dr up to the dropped h); integrand in x: r^2 (|z_r|^2 + |z|^2/r^2) = |z_x|^2 + |z|^2
        def q1(wn, wm): return (dZ*(wm[:, None]**2)).conj().T@dZ + (Zf*(wn[:, None]**2)).conj().T@Zf
        res['N1'] = gram(q1(np.ones(n+1), np.ones(n))); res['N1U'] = gram(q1(uw, um))
        # y_S core data (psi_f in H^1_0(1,RB): zero-flux data), and 'F': free f_theta on r<RB
        dm = (rr < RB) if not EXT else ((rr > RA) & (rr < R*np.exp(-0.05))); dmi = np.where(dm)[0]
        Dr = sp.diags([-np.ones(ni-1), np.ones(ni-1)], [-1, 1], shape=(ni, ni))/(2*h); Dr = (sp.diags(np.exp(-x[1:n]))@Dr).tocsr()
        B = Dr[:, dmi]; V = B.conj().T@Y; Kd = Ad[dmi][:, dmi].tocsc(); KL = sla.splu(Kd)
        KV = KL.solve(V.real) + 1j*KL.solve(V.imag); res['yS'] = gram(V.conj().T@KV)
        Yd = Y[dmi]; res['ySF'] = gram((Yd/rr[dmi, None]**2).conj().T@Yd)
    return res
if __name__ == '__main__':
    hx = float(sys.argv[1]); ms = sys.argv[2].split(','); ks = [float(v) for v in sys.argv[3:]]
    for k in ks:
        for mm in ms:
            o = run(hx, mm, k)
            print(f"k={k:g} m={mm} OUT={OUT} " + " ".join(f"{a}={b:.4e}" for a, b in o.items()), flush=True)
