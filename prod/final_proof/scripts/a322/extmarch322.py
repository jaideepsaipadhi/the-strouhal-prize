"""322: exterior MARCH (Born iteration) for xbar_ext and its a-posteriori residual Y_ext (Theorem 322), k = 1 linear prototype. IND.
xbar_ext = a_u e^{-g d} + e^{-i t d} V(d),  V(0) = a_V  ((a_u, a_V) = value+slope match to the interior polynomial at S),
V' + (g - i t) V = e^{i t d} F[xbar],  F[y] = -C (S y - ell y)  (S over ALL sources: interior via L^int_xi(S), exterior via L/R fields)
Born:  V^{j+1} from F[xbar^j];  after J sweeps the residual R = y' + g y - F[y] of the final xbar is evaluated with the same machinery.
Mesh: uniform H to D1, then geometric to DMAX (V-class quantities are slow there; carrier factored out exactly).
argv: sol.npz [J] [H] [D1] [DMAX]"""
import sys, numpy as np, math, json
from base322 import M
k = 1; g = M.gam(k); t = M.th(k); nu = M.nu; R0 = M.R0; xi, wxi = M.xi, M.wxi
a = sys.argv; z = np.load(a[1]); J = int(a[2]) if len(a) > 2 else 4; H = float(a[3]) if len(a) > 3 else 0.25
D1 = float(a[4]) if len(a) > 4 else 2e4; DMAX = float(a[5]) if len(a) > 5 else 2e6
s_n, tt, y = z['s'], z['tt'], z['y']; S = s_n[-1]; X = R0+S; n = len(s_n)-1
def bary(tn, tp):
    m = len(tn)-1; w = (-1.0)**np.arange(m+1); w[0] *= .5; w[-1] *= .5
    dd = tp[:, None]-tn[None, :]; hit = np.abs(dd) < 1e-14; dd[hit] = 1; Mx = w[None, :]/dd; Mx /= Mx.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); Mx[r] = 0; Mx[r, c_] = 1; return Mx
jj = np.arange(n+1); c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**jj; c = c[::-1]*((-1)**n)
T = tt[:, None]-tt[None, :]; D = (c[:, None]/c[None, :])/(T+np.eye(n+1)); D -= np.diag(D.sum(1)); D *= 2/S
yS, dyS = y[-1], D[-1]@y
au, aV = np.linalg.solve(np.array([[1, 1], [-g, -1j*t-1/X]], complex), [yS, dyS])
gx, gw = np.polynomial.legendre.leggauss(max(4*n, 800)); sp = S*(1+gx)/2; wsp = gw*S/2; yi = bary(tt, gx)@y; xsp = R0+sp
Lint = np.array([np.sum(wsp*np.exp(-(q+1j*t)*(S-sp))*2*np.sqrt(np.pi*nu*xsp)*np.exp(-nu*xsp*q*q)*yi/xsp) for q in xi])
d = np.arange(0, D1+H/2, H); gr = 1.002
while d[-1] < DMAX: d = np.append(d, d[-1]+(d[-1]-d[-2])*gr) if d[-1] > D1-H else np.append(d, d[-1]+H)
x = X+d; N = len(d); hs = np.diff(d); nq = len(xi)
def wts(al, h):
    zz = np.multiply.outer(al, h); sm = np.abs(zz) < 1e-4; zs = np.where(sm, 1, zz)
    A = np.where(sm, .5-zz/6, (1-(1+zz)*np.exp(-zz))/zs**2); B = np.where(sm, 1-zz/2, (1-np.exp(-zz))/zs)-A
    return np.exp(-zz), h*A, h*B
def fwd(al, f):
    E, wa, wb = wts(al, hs); L = np.zeros(f.shape, complex)
    for i in range(N-1): L[..., i+1] = E[..., i]*L[..., i]+wa[..., i]*f[..., i]+wb[..., i]*f[..., i+1]
    return L
def bwd(al, f):
    E, wa, wb = wts(al, hs); R = np.zeros(f.shape, complex)
    for i in range(N-2, -1, -1): R[..., i] = E[..., i]*R[..., i+1]+wa[..., i]*f[..., i]+wb[..., i]*f[..., i+1]
    return R
q = xi[:, None]; Pm = 2*np.sqrt(np.pi*nu*x[None, :])*np.exp(-nu*x[None, :]*q**2)
b2 = nu*x[None, :]; Qx = np.sqrt(2*np.pi*b2)*np.exp(-b2*q*q/2)*(.5+b2*q*q/2)*x[None, :]; Pr = 2*np.sqrt(np.pi*b2)*np.exp(-b2*q*q)
ell = np.sum(wxi[:, None]*Qx/x[None, :]*Pr*(1j*t/(t*t+q*q)), 0); C = M.Mk(k, x)/np.abs(ell)
ph = np.exp(-1j*t*d); Lhom = np.exp(-(q+1j*t)*d[None, :])*Lint[:, None]
# TWO-PHASE split (Theorem 322 exterior): u-class (slow in the gauged frame) and V-class (e^{-i t d} x slow).
# Sources u give L^u = (slow particular, u-class) - e^{-al d} Lslow0 (homogeneous, V-class); R^u is u-class (no homogeneous part: R(inf) = 0).
def classes(u, V):
    fu = Pm*u[None, :]/x[None, :]; al = xi+1j*t
    gl = -np.real((fu[:, 1]-fu[:, 0])/(hs[0]*fu[:, 0]))                       # local log-decay of the source at d = 0
    Ls0 = fu[:, 0]/(al-gl)                                                    # slow particular value at d = 0 (1st order)
    Lu = fwd(al, fu)+np.exp(-al[:, None]*d[None, :])*Ls0[:, None]; Ru = bwd(xi-1j*t, fu)
    fV = Pm*V[None, :]/x[None, :]; LV = fwd(xi+0j, fV); RV = bwd(xi+0j, fV)
    Fu = -C*(np.sum(wxi[:, None]*Qx*.5*(Ru-Lu), 0)-ell*u)
    FVs = -C*(np.sum(wxi[:, None]*Qx*.5*(np.exp(-(q+0j)*d[None, :])*(Ls0[:, None]-Lint[:, None])+RV-LV), 0)-ell*V)   # / ph already
    return Fu, FVs
def march(al, G, y0):
    E, wa, wb = wts(np.array(al), hs); o = np.zeros(N, complex); o[0] = y0
    for i in range(N-1): o[i+1] = E[i]*o[i]+wa[i]*G[i]+wb[i]*G[i+1]
    return o
u = au*np.exp(-g*d).astype(complex); V = aV*(X/x).astype(complex); hist = []
for it in range(J):
    Fu, FV = classes(u, V); un = march(g, Fu, au); Vn = march(g-1j*t, FV, aV)
    hist.append(float(np.max((np.abs(un-u)+np.abs(Vn-V))*(x/R0)**.25))); u, V = un, Vn
    print(f"  Born sweep {it+1}: sup_W(|du|+|dV|) = {hist[-1]:.3e}", flush=True)
Fu, FV = classes(u, V); yv = u+ph*V
Ru_ = np.gradient(u, d)+g*u-Fu; RV_ = np.gradient(V, d)+(g-1j*t)*V-FV; R = Ru_+ph*RV_
e = march(g, Ru_, 0)+ph*march(g-1j*t, RV_, 0)
W = (x/R0)**.25; Ye = W*np.abs(e); im = int(np.argmax(Ye)); far = d > 0.5*DMAX
out = dict(sol=a[1], S=S, X=X, J=J, H=H, D1=D1, DMAX=DMAX, N=N, au=abs(au), aV=abs(aV), born=hist,
           Y_ext=float(Ye.max()), Y_ext_at_d=float(d[im]), R_sup=float(np.max(W*np.abs(R))), R_far=float(np.max((W*np.abs(R))[far])),
           V_W_at=[float(W[i]*abs(V[i])) for i in [0, int(100/H), int(1000/H), int(1e4/H), N-1]],
           Wy_at=[float(W[i]*abs(yv[i])) for i in [0, int(100/H), int(1000/H), int(1e4/H), N-1]])
print(json.dumps(out)); json.dump(out, open(a[1].replace('sol322_', 'extmarch322_').replace('.npz', f'_J{J}.json'), 'w'), indent=1)
# ---- interface defect: interior rows were built with n_xi from the 2-parameter ansatz (interior322 DTN=match);
#      the composite xbar uses the MARCHED exterior, whose true moments are R_xi(S) = Ru(0) + RV(0).  Interior residual induced:
#      r_ifc(s) = C(x) sum_xi w Q x 1/2 e^{-(xi - i t)(S - s)} dn_xi ,  Y_ifc = sup W |D^{-1} r_ifc| on [0,S] (+ carried past S, decays)
fu = Pm*u[None, :]/x[None, :]; fV = Pm*V[None, :]/x[None, :]
Rtrue0 = bwd(xi-1j*t, fu)[:, 0]+bwd(xi+0j, fV)[:, 0]
dd = np.concatenate([np.linspace(0, 200, 4001), 200*np.exp(np.linspace(0, math.log(1e5), 6001))[1:]]); xe = X+dd
nans = np.zeros(nq, complex)
for iq, qq in enumerate(xi):
    Pe = 2*np.sqrt(np.pi*nu*xe)*np.exp(-nu*xe*qq*qq)
    nans[iq] = au*np.trapezoid(np.exp(-(qq-1j*t+g)*dd)*Pe/xe, dd)+aV*np.trapezoid(np.exp(-qq*dd)*(X/xe)*Pe/xe, dd)
dn = Rtrue0-nans
si = np.linspace(0, S, 24001); xin = R0+si; b2i = nu*xin[None, :]
Qi = np.sqrt(2*np.pi*b2i)*np.exp(-b2i*q*q/2)*(.5+b2i*q*q/2)*xin[None, :]; Pri = 2*np.sqrt(np.pi*b2i)*np.exp(-b2i*q*q)
elli = np.sum(wxi[:, None]*Qi/xin[None, :]*Pri*(1j*t/(t*t+q*q)), 0); Ci = M.Mk(k, xin)/np.abs(elli)
ri = Ci*np.sum(wxi[:, None]*Qi*.5*np.exp(-(q-1j*t)*(S-si[None, :]))*dn[:, None], 0)
hi = np.diff(si); Ei, wai, wbi = wts(np.array(g), hi); ei = np.zeros(len(si), complex)
for i in range(len(si)-1): ei[i+1] = Ei[i]*ei[i]+wai[i]*ri[i]+wbi[i]*ri[i+1]
Wi = (xin/R0)**.25; out.update(dn_max=float(np.max(np.abs(dn))), dn_rel=float(np.max(np.abs(dn))/np.max(np.abs(Rtrue0))),
                                 r_ifc_sup=float(np.max(Wi*np.abs(ri))), Y_ifc=float(np.max(Wi*np.abs(ei))))
print(f"interface: |dn|max={out['dn_max']:.3e} (rel {out['dn_rel']:.2e}), interior residual sup {out['r_ifc_sup']:.3e}, Y_ifc={out['Y_ifc']:.3e}")
json.dump(out, open(a[1].replace('sol322_', 'extmarch322_').replace('.npz', f'_J{J}.json'), 'w'), indent=1)
np.save(a[1].replace('sol322_', 'nxi322_').replace('.npz', '.npy'), Rtrue0)
