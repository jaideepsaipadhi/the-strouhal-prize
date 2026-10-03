"""164 (v28; supersedes the 144 version, kept as gs_sup_v27.py.bak): certified sup over r in cell, theta, t of
|sym grad U| (G_sym) and |grad U|_op = |sym| + |omega|/2 (G_full, exact in 2-D) of the TOTAL orbit field
U = x-bar (psi = uniform + psi_base + Galerkin part, t-dependent), per doc80 element.   Field as in 144 s1:
   r^2 e_rr = r psi_rth - psi_th,  r^2 e_rth = (-r^2 psi_rr + r psi_r + psi_thth)/2,  r^2 omega = -(r^2 psi_rr + r psi_r + psi_thth)
   F := r^2 (e_rr + i e_rth),  W := r^2 omega / 2;   G_sym = sup|F|/r^2,  G_full = sup(|F| + |W|)/r^2.
RIGOUR (fixes REFEREE 142-145 / 144(b)):
 * Galerkin part: on each orbit element the basis functions are EXACT polynomials in xi (quintic Hermite with rational
   coefficients x arb scale factors; bubbles (1-xi^2)^3 P_n^(3,3)/||P_n|| with rational Jacobi coefficients and an arb
   normalisation).  They are built in arb (flint), NOT interpolated.  P_km = r^2 z_km is an exact polynomial of degree
   <= p in xi with coefficients sum_j c_kmj (arb poly_j); the float product carries the a-priori Higham bound
   gamma_n |c||X| + |c| rad(X).  Taylor re-expansion at the cell midpoint carries gamma_{2d+2} |a||T| + err|T|.
 * Base flow psi_base = (r - 2 + 1/r) sin th is NOT polynomial: its (k=0, m=+-1) contribution to F, W (point value at
   r_mid) and to dF/dr, dW/dr (enclosure on the arb BALL [r0, r1]) is evaluated in closed form in arb.
 * Cell bound on [r0, r1] x T^2:  sup|F| <= max_grid|F(r_mid)| + eps_fft + sum_km err_km
        + (pi/N_th) sum|m||F_km(r_mid)| + (pi/N_tau) sum|k||F_km(r_mid)|
        + (h/2) sum_km sup_cell|P'_km|  (Galerkin; P'_km expanded EXACTLY in Taylor form at r_mid: sum_q q|D_q| dl^(q-1))
        + (h/2) sum_{m=+-1} sup_ball|P'_base,m|,                              then / r0^2.
   eps_fft = 5 log2(N) u sqrt(N) ||A||_2 + 2u sum|A| (FFT backward-error bound, unnormalised).  Sums of positive floats
   are inflated by (1 + 1e-9); final combination in arb.  Label: exact algebra in arb + a-priori IEEE rounding bounds
   (not arb end-to-end; same label as 142's C-R).
SIZE: read from the checkpoint meta (meta['size_spec'] / meta['size'] via gal_core.size_str); an explicit SIZE must agree.
Usage: python3 gs_sup.py ORBIT.npz [SIZE] [out.json]
Env:   GS_NTH, GS_NTAU (default: pow2 >= 8M, 8K, min 1024/128), GS_SUB (cell width / r, default 0.004),
       GS_RMIN (only orbit elements with b > RMIN), GS_PROCS (worker processes over orbit elements, default 1)."""
import sys, os, json, time, math
d0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, d0); sys.path.insert(0, d0 + '/gal')
import numpy as np
from flint import arb, fmpq, fmpq_mat, ctx
import gal_core as gc, gal_fourier as gf, gal_bc
from gal_basis import RadialBasis
ctx.prec = 128
U = 2.0**-53
def gam(n): return n*U/(1 - n*U)

# ------------------------------------------------------------------ arguments / size from meta
args = sys.argv[1:]
orb = args[0]
Z = np.load(orb, allow_pickle=True)
if 'x' not in Z.files:
    sys.exit("gs_sup: %s has no packed 'x' (DNS state checkpoint?); use a gal_dns / gal_newton output npz" % orb)
meta = json.loads(str(Z['meta'])) if 'meta' in Z.files else {}
msize = meta.get('size_spec') or meta.get('size')
size = args[1] if len(args) > 1 and not args[1].endswith('.json') else None
if msize is None and size is None: sys.exit("gs_sup: no size in meta; pass SIZE")
if msize is not None and size is not None and gc.size_str(msize) != gc.size_str(size):
    sys.exit("gs_sup: SIZE %s != meta size %s" % (gc.size_str(size), gc.size_str(msize)))
size = gc.size_str(size or msize)
outs = [a for a in args[1:] if a.endswith('.json')]
out = outs[0] if outs else os.path.join(d0, 'gs_sup_' + os.path.basename(orb).replace('.npz', '') + '.json')
S = gc.parse_size(size); K, M = S['K'], S['M']
Bs = gc.make_basis(size)
x = Z['x']
nx = gc.x_len(size)          # Fix B (v93 zone): zone-aware length/unpack; the Z token comes from the meta size
if len(x) != nx: sys.exit("gs_sup: len(x) %d != %d for size %s" % (len(x), nx, size))
if 'n_radial' in meta and int(meta['n_radial']) != Bs.n: sys.exit("gs_sup: n_radial mismatch")
c, Om = gc.unpack_x(np.asarray(x), size); c = np.asarray(c)
p2 = lambda n: 1 << max(0, math.ceil(math.log2(n)))
NTH = int(os.environ.get('GS_NTH', max(1024, p2(8*M)))); NTAU = int(os.environ.get('GS_NTAU', max(128, p2(8*K))))
SUB = float(os.environ.get('GS_SUB', 0.004)); RMIN = float(os.environ.get('GS_RMIN', 1)); PROCS = int(os.environ.get('GS_PROCS', 1))
assert NTH > 2*M and NTAU > 2*K, 'grid must exceed the Fourier support'
kk = np.arange(-K, K+1)[:, None]; mm = np.arange(-M, M+1)[None, :]
km_k = np.abs(np.broadcast_to(kk, (2*K+1, 2*M+1))).ravel().astype(float)
km_m = np.abs(np.broadcast_to(mm, (2*K+1, 2*M+1))).ravel().astype(float)
D80 = RadialBasis.from_layout('doc80', delta=1/128).elems

# ------------------------------------------------------------------ exact basis polynomials (arb, monomial in xi)
def _herm_exact():
    A = fmpq_mat(6, 6)
    for s, xv in enumerate((-1, 1)):
        for q in range(3):
            for k in range(q, 6):
                A[3*s+q, k] = fmpq(math.prod(range(k-q+1, k+1))*xv**(k-q))
    return A.inv()        # A[row=dof, col=monomial];  inv[:, 3s+q] = monomial coefficients of H_{s,q}
HCX = _herm_exact()
def _jacobi33(n):      # monomial coefficients (fmpq) of P_n^(3,3)(x) = 2^-n sum_s C(n+3,n-s) C(n+3,s) (x-1)^s (x+1)^(n-s)
    out = [fmpq(0)]*(n+1)
    for s in range(n+1):
        cf = fmpq(math.comb(n+3, n-s)*math.comb(n+3, s), 2**n)
        pa = [math.comb(s, i)*(-1)**(s-i) for i in range(s+1)]; pb = [math.comb(n-s, i) for i in range(n-s+1)]
        for i, u in enumerate(pa):
            for j, v in enumerate(pb): out[i+j] += cf*u*v
    return out
_BUB = {}
def _bubble_exact(n):
    if n not in _BUB:
        norm2 = arb(2)**7/(2*n+7)*arb(math.factorial(n+3))**2/(arb(math.factorial(n+6))*math.factorial(n))
        w = [1, 0, -3, 0, 3, 0, -1]       # (1-xi^2)^3
        J = _jacobi33(n); o = [fmpq(0)]*(n+7)
        for i, u in enumerate(w):
            if u:
                for j, v in enumerate(J): o[i+j] += u*v
        s = 1/norm2.sqrt()
        _BUB[n] = [arb(q.p)/arb(q.q)*s for q in o]
    return _BUB[n]
def elem_polys(e):
    """[(j, [arb coeffs in xi])] for the dofs living on element e (exact functions)."""
    a, b = Bs.elems[e]; h = arb(b) - arb(a); res = []
    for (i, q), j in Bs.vertex_idx.items():
        for ee, s in ((i-1, 1), (i, 0)):
            if ee == e:
                fac = (h/2)**q/arb(float(Bs.hnode[i]))**q
                res.append((j, [arb(HCX[k, 3*s+q].p)/arb(HCX[k, 3*s+q].q)*fac for k in range(6)]))
    for (ee, n), j in Bs.bubble_idx.items():
        if ee == e: res.append((j, _bubble_exact(n)))
    return res
def pder(pc): return [pc[k]*k for k in range(1, len(pc))] or [arb(0)]
def pmul(p1, p2):
    o = [arb(0)]*(len(p1)+len(p2)-1)
    for i, u in enumerate(p1):
        for j, v in enumerate(p2): o[i+j] += u*v
    return o
def padd(*ps):
    n = max(len(p) for p in ps); o = [arb(0)]*n
    for p in ps:
        for i, v in enumerate(p): o[i] += v
    return o
def mid_rad(pc, L):
    m = np.zeros(L); r = np.zeros(L)
    for i, v in enumerate(pc):
        m[i] = float(v.mid()); r[i] = float(v.rad())*(1+1e-6) + abs(m[i])*2*U
    return m, r

# ------------------------------------------------------------------ base flow (closed form, arb)
def fder(r, d):   # d-th derivative of f(r) = r - 2 + 1/r (arb, ball allowed)
    if d == 0: return r - 2 + 1/r
    if d == 1: return 1 - 1/r**2
    return arb((-1)**d*math.factorial(d))/r**(d+1)
def base_FW(r, deriv=False):
    """{m: ((ReF, ImF), (ReW, ImW))} of r^2 z for psi_base mode m = +-1 (coefficient sgn f/(2i), gal_bc.base_modes);
    deriv=True -> d/dr.  F = i m (r ps' - ps) + (i/2)(-r^2 ps'' + r ps' - ps) = sgn (m A + Bq/2)/2 (real),
    W = -(1/2)(r^2 ps'' + r ps' - ps) = i sgn Wq/4."""
    f = [fder(r, d) for d in range(4)]; out = {}
    if not deriv:
        A = r*f[1] - f[0]; Bq = -r*r*f[2] + r*f[1] - f[0]; Wq = r*r*f[2] + r*f[1] - f[0]
    else:
        A = r*f[2]; Bq = -r*f[2] - r*r*f[3]; Wq = 3*r*f[2] + r*r*f[3]
    for m in (1, -1):
        sgn = m
        out[m] = ((sgn*(m*A + Bq/2)/2, arb(0)), (arb(0), sgn*Wq/4))
    return out

def old_fields(r):
    """144's float field evaluation (gal_basis.eval + gal_bc.base_modes) -- cross-check only, not in the bound."""
    ps = [np.einsum('kmj,rj->rkm', c, Bs.eval(r, q)) for q in range(3)]
    for m, g in gal_bc.base_modes(r).items():
        for q in range(3): ps[q][:, K, M+m] += g[q]
    R = r[:, None, None]; im = 1j*mm[None]; m2 = (mm**2)[None]
    return (im*(R*ps[1] - ps[0]) + 0.5j*(-R**2*ps[2] + R*ps[1] - m2*ps[0]), -0.5*(R**2*ps[2] + R*ps[1] - m2*ps[0]))

# ------------------------------------------------------------------ per orbit element
def do_element(e):
    a, b = Bs.elems[e]; am, bh = (a+b)/2, (b-a)/2; A_, B_ = arb(a), arb(b); am_a, bh_a = (A_+B_)/2, (B_-A_)/2
    pol = elem_polys(e); idx = [j for j, _ in pol]; n_loc = len(idx); d = max(len(p) for _, p in pol) + 1
    rpol = [am_a, bh_a]; r2 = pmul(rpol, rpol)
    Xs = {k: np.zeros((n_loc, d)) for k in 'ABCD'}; Rs = {k: np.zeros((n_loc, d)) for k in 'ABCD'}
    for t, (j, ph) in enumerate(pol):
        d1 = [v/bh_a for v in pder(ph)]; d2 = [v/bh_a for v in pder(d1)]
        rd1 = pmul(rpol, d1)
        polys = dict(A=padd(rd1, [-v for v in ph]), B=pmul(r2, d2), C=rd1, D=ph)
        for k, pc in polys.items(): Xs[k][t], Rs[k][t] = mid_rad(pc, d)
    cl = c[:, :, idx].reshape(-1, n_loc); ca = np.abs(cl)
    P = {k: cl @ Xs[k] for k in 'ABCD'}
    Eab = {k: gam(n_loc+2)*(ca @ np.abs(Xs[k])) + ca @ Rs[k] for k in 'ABCD'}
    m = np.broadcast_to(mm, (2*K+1, 2*M+1)).reshape(-1, 1).astype(float)
    PF = 1j*m*P['A'] + 0.5j*(-P['B'] + P['C'] - m**2*P['D']); PW = -0.5*(P['B'] + P['C'] - m**2*P['D'])
    absF = np.abs(m)*np.abs(P['A']) + 0.5*(np.abs(P['B']) + np.abs(P['C']) + m**2*np.abs(P['D']))
    EF = np.abs(m)*Eab['A'] + 0.5*(Eab['B'] + Eab['C'] + m**2*Eab['D']) + 8*U*absF
    EW = 0.5*(Eab['B'] + Eab['C'] + m**2*Eab['D']) + 8*U*absF
    del P, Eab, absF
    jj = np.arange(d)
    E0F = (EF.sum(1) + gam(2*d+2)*np.abs(PF).sum(1)).sum(); E0W = (EW.sum(1) + gam(2*d+2)*np.abs(PW).sum(1)).sum()
    ib = [K*(2*M+1) + M + 1, K*(2*M+1) + M - 1]                                  # flat (k=0, m=+1), (k=0, m=-1)
    br = sorted({a, b} | {q for ab in D80 for q in ab if a < q < b})
    cells = []; xdef = 0.0
    for lo, hi in zip(br[:-1], br[1:]):
        n = int(np.ceil((hi-lo)/(SUB*lo)))
        for i in range(n):
            r0 = lo + (hi-lo)*i/n; r1 = lo + (hi-lo)*(i+1)/n; rm = (r0+r1)/2; hc = r1 - r0
            xm = (rm - am)/bh; dl = hc/(2*bh)*(1+1e-12)
            T = np.array([[math.comb(j, q)*xm**(j-q) if j >= q else 0.0 for q in range(d)] for j in range(d)]); Ta = np.abs(T)
            DF = PF @ T; DW = PW @ T                                   # Taylor coefficients at xm (exact polynomial)
            eDF = EF @ Ta + gam(2*d+2)*(np.abs(PF) @ Ta); eDW = EW @ Ta + gam(2*d+2)*(np.abs(PW) @ Ta)
            wq = np.array([q*dl**(q-1) if q else 0.0 for q in range(d)])/bh   # sup_cell|dP/dr| <= sum_q q |D_q| dl^(q-1) / bh
            LF = float(((np.abs(DF) + eDF) @ wq).sum())*(1+1e-9); LW = float(((np.abs(DW) + eDW) @ wq).sum())*(1+1e-9)
            Fm = DF[:, 0].copy(); Wm = DW[:, 0].copy(); ef = eDF[:, 0]; ew = eDW[:, 0]
            E0F, EmF, EkF = ef.sum(), (km_m*ef).sum(), (km_k*ef).sum(); E0W, EmW, EkW = ew.sum(), (km_m*ew).sum(), (km_k*ew).sum()
            ebF = ebW = 0.0; LbF = LbW = arb(0)
            bv = base_FW(arb(rm)); bd = base_FW(arb(rm, hc/2*(1+1e-12)), deriv=True)
            for mb, fi in zip((1, -1), ib):
                (fr, fim), (wr, wi) = bv[mb]
                vF = float(fr.mid()) + 1j*float(fim.mid()); vW = float(wr.mid()) + 1j*float(wi.mid())
                Fm[fi] += vF; Wm[fi] += vW
                ebF += float(fr.rad()) + float(fim.rad()) + 4*U*(abs(vF) + abs(Fm[fi]))
                ebW += float(wr.rad()) + float(wi.rad()) + 4*U*(abs(vW) + abs(Wm[fi]))
                (dfr, dfi), (dwr, dwi) = bd[mb]
                LbF += abs(dfr) + abs(dfi); LbW += abs(dwr) + abs(dwi)
            if i == 0 and lo == a:                                               # cross-check vs 144's float path
                oF, oW = old_fields(np.array([rm]))
                sc = max(1.0, np.abs(Fm).max())
                xdef = max(xdef, np.abs(oF[0].ravel() - Fm).max()/sc, np.abs(oW[0].ravel() - Wm).max()/sc)
            A2 = Fm.reshape(2*K+1, 2*M+1); B2 = Wm.reshape(2*K+1, 2*M+1)
            ik, im_ = np.arange(-K, K+1) % NTAU, np.arange(-M, M+1) % NTH
            G = np.zeros((NTAU, NTH), complex); G[np.ix_(ik, im_)] = A2
            gF = np.abs(np.fft.ifft2(G)*(NTAU*NTH))
            G[np.ix_(ik, im_)] = B2
            gW = np.abs(np.fft.ifft2(G)*(NTAU*NTH)); del G
            N = NTAU*NTH
            ffe = lambda X: (5*math.log2(N)*U*math.sqrt(N)*float(np.linalg.norm(X)) + 2*U*float(np.abs(X).sum()))*(1+1e-9)
            gS = float(gF.max()); gT = float((gF + gW).max())
            aF = (np.pi/NTH)*float((km_m*np.abs(Fm)).sum()) + (np.pi/NTAU)*float((km_k*np.abs(Fm)).sum())
            aW = (np.pi/NTH)*float((km_m*np.abs(Wm)).sum()) + (np.pi/NTAU)*float((km_k*np.abs(Wm)).sum())
            errF = E0F + ebF + ffe(A2) + (np.pi/NTH)*(EmF + ebF) + (np.pi/NTAU)*EkF
            errW = E0W + ebW + ffe(B2) + (np.pi/NTH)*(EmW + ebW) + (np.pi/NTAU)*EkW
            R0 = arb(r0)**2; hr = arb(hc)/2; inf = arb(1) + arb('1e-9')
            Gs = (arb(gS) + arb(aF)*inf + hr*(arb(LF) + LbF) + arb(errF)*inf)/R0
            Gf = (arb(gT) + (arb(aF) + arb(aW))*inf + hr*(arb(LF) + arb(LW) + LbF + LbW) + (arb(errF) + arb(errW))*inf)/R0
            cells.append(dict(r0=r0, r1=r1, Gsym=float(Gs.upper()), Gfull=float(Gf.upper()),
                              Gsym_grid=gS/r0**2, Gfull_grid=gT/r0**2,
                              parts=[v/r0**2 for v in (gS, aF, hc/2*(LF + float(LbF.upper())), errF)]))
    return e, cells, dict(a=a, b=b, n_loc=n_loc, deg=d-2, E0F=E0F, E0W=E0W, xdef=xdef)

def selftest():
    """exact-poly basis vs gal_basis float eval, d^0..2 (sanity of the transcription; not part of the bound)."""
    dm = 0.0
    for e in range(len(Bs.elems)):
        a, b = Bs.elems[e]; xi = np.linspace(-1, 1, 9); r = (a+b)/2 + (b-a)/2*xi
        for q in range(3):
            ref = Bs.eval(r, q)
            for j, ph in elem_polys(e):
                pc = [float(v.mid()) for v in ph]
                for _ in range(q): pc = [pc[k]*k*2/(b-a) for k in range(1, len(pc))] or [0.0]
                val = np.polynomial.polynomial.polyval(xi, pc)
                sc = max(1.0, np.abs(ref[:, j]).max()); dm = max(dm, np.abs(val - ref[:, j]).max()/sc)
    return dm

if __name__ == '__main__':
    t0 = time.time()
    print(f"orbit {orb} size {size} Omega {Om:.10f} Re {meta.get('Re')} |R| {meta.get('res')} grid {NTAU}x{NTH} SUB {SUB} RMIN {RMIN} procs {PROCS}")
    st = selftest(); print(f"selftest: exact basis vs gal_basis.eval (d^0..2, rel) {st:.2e}", flush=True)
    assert st < 1e-8, 'exact basis transcription mismatch'
    todo = [e for e, (a, b) in enumerate(Bs.elems) if b > RMIN]
    if PROCS > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(PROCS) as pool: res = pool.map(do_element, todo, chunksize=1)
    else:
        res = [do_element(e) for e in todo]
    res.sort(key=lambda t: t[0])
    cells = [q for _, cs, _ in res for q in cs]
    print(f"{len(cells)} radial cells; {time.time()-t0:.0f}s")
    print("per orbit element: [a, b] n_loc deg | sum_km eval-err F, W (abs, on r^2 z) | x-check vs 144 float path (rel)")
    for _, _, inf in res: print("   [%8.3f,%8.3f] %3d %3d | %.1e %.1e | %.1e" % tuple(inf.values()))
    assert max(inf['xdef'] for _, _, inf in res) < 1e-8, 'exact path disagrees with float path'
    els = []
    for i, (a, b) in enumerate(D80):
        cs = [q for q in cells if q['r0'] < b - 1e-12 and q['r1'] > a + 1e-12]
        if not cs: continue
        e = dict(e=i+1, a=a, b=b, Gsym=max(q['Gsym'] for q in cs), Gfull=max(q['Gfull'] for q in cs),
                 Gsym_grid=max(q['Gsym_grid'] for q in cs), Gfull_grid=max(q['Gfull_grid'] for q in cs))
        els.append(e); w = max(cs, key=lambda q: q['Gsym'])
        print("e%02d [%9.4f,%9.4f]  G_sym <= %.5f (grid %.5f)   G_full <= %.5f (grid %.5f) | grid/ang/rad/err %s"
              % (i+1, a, b, e['Gsym'], e['Gsym_grid'], e['Gfull'], e['Gfull_grid'], ' '.join('%.1e' % v for v in w['parts'])))
    json.dump(dict(orbit=os.path.abspath(orb), size=size, Omega=Om, NTH=NTH, NTAU=NTAU, SUB=SUB, version='v28-164',
                   elements=els, cells=cells), open(out, 'w'))
    print("wrote", out, f"{time.time()-t0:.0f}s")
