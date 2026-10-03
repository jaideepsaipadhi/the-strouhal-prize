"""340: RESIDUAL test of the street k=2 closure sign against a converged orbit (IND, float).
Replaces 339's single-radius sign heuristic (k=1/k=2 relative phase drifts with x, so one radius means nothing).
On the wake arc at radius r (x ~ r, eta = r sin th/sqrt(nu r)), with 328's basis psi_m(eta/sqrt2):
  C1(x) = c_{1,0}(x),  C2(x) = c_{2,1}(x)                          (measured eta-profiles, dense in r)
street329/328 k=2, m=cls(2)=1 row (n_eta=1), written for the full (carrier-included) amplitude:
  D2 C2 := C2' - lam_2 C2 - C2/(4x)   =   -b * s * C1^2 ,   b >= 0  (beta_11 < 0 in street312; s = T_{1;00}/T_{0;01} or 325's +1)
  lam_k = (1 - sqrt(1 + 4i nu k Om))/(2nu) (Oseen spatial root; Om from the orbit).  C2' is taken on the envelope
  C2 e^{-lam_2 x} by centred finite differences across radii (step DR), so the fast carrier phase is not differenced.
Time convention: chosen by which of lam / conj(lam) makes the HOMOGENEOUS k=1 row (C1' - lam_1 C1 - C1/(4x) ~ -g1-ish) smaller.
Fits on x in [XA, XB]:  s = -2 (Galerkin) and s = +1 (325): best b >= 0, relative residual ||R||/||D2 C2||;
  free: complex kappa = argmin ||D2 C2 - kappa C1^2||  ->  s_eff direction = -kappa/|kappa| (real negative => Galerkin sign).
Part (2): |c10|(r), phase(r) at r = XA..XB step 5; smooth model log|c10| linear + phase linear fitted on [XA, XB-25];
  deviation in the last element strip flags a boundary-layer artefact; recommends a reading radius.
usage: [R340_NEL=n (window over last n elements; v88)] GAL_R=<R> OMP_NUM_THREADS=1 python3 resid340.py ORBIT.npz [XA=240] [XB=R] [ETA=8] [DR=0.5]"""
import sys, os, math
HERE = os.path.dirname(os.path.abspath(__file__)); A232 = os.path.join(os.path.dirname(HERE), 'a232')
ORB = sys.argv[1]; XA = float(sys.argv[2]) if len(sys.argv) > 2 else 240.0
XB = float(sys.argv[3]) if len(sys.argv) > 3 else None; ETA = float(sys.argv[4]) if len(sys.argv) > 4 else 8.0
DR = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5
pre = open(os.path.join(A232, 'trace232.py')).read().split("col = [at(xv)")[0]
sys.argv = ['trace232.py', ORB, '1.0']; g = {'__file__': os.path.join(A232, 'trace232.py'), '__name__': 't340'}
NEL = int(os.environ.get('R340_NEL', '1'))   # v88: window spans the last NEL elements (graded meshes: last element ~h wide)
_src = compile(pre, 'trace232_prefix', 'exec'); GS = []
for _j in range(NEL):
    if NEL > 1: os.environ['TRACE232_ELEM'] = str(-NEL + _j)
    gj = dict(g); exec(_src, gj); GS.append(gj)
os.environ.pop('TRACE232_ELEM', None); g = GS[-1]
import numpy as np
from numpy.polynomial.hermite import hermval
K, nu, at, am, bh, Om = g['K'], g['nu'], g['at'], g['am'], g['bh'], g['Om']
mv = np.arange(-g['M'], g['M']+1)
def hf(m, x):
    c = np.zeros(m+1); c[m] = 1
    return hermval(x, c)*np.exp(-x*x/2)/math.sqrt(2**m*math.factorial(m)*math.sqrt(math.pi))
_ab = [(float(q['am'].mid()-q['bh'].mid()), float(q['am'].mid()+q['bh'].mid())) for q in GS]
a0, b0 = _ab[0][0], _ab[-1][1]
def _pick(r):
    for q, (aa, bb) in zip(GS, _ab):
        if r <= bb + 1e-12: return q
    return GS[-1]
XB = b0 if XB is None else min(XB, b0); XA = max(XA, a0)
_ZG = [q.get('_ZM') for q in GS]   # v93 ZONE_SPEC sec.8: per-element M_e (trace232 prefix clips bands)
if any(v is not None for v in _ZG): print("zone: per-element M_e " + str(_ZG) + " ({'in': %s, 'out': %s})" % (GS[-1].get('_Min'), g['M']))
print(f"elements x{NEL} [{a0:.1f},{b0:.1f}]  K={K}  Omega={Om:.6f}  nu={nu:.6f}  window [{XA:.1f},{XB:.1f}]  DR={DR}")
if K < 2: sys.exit("K<2: no second harmonic")
def coeffs(r):
    q = _pick(r); xv = min(1.0, max(-1.0, (r - float(q['am'].mid()))/float(q['bh'].mid()))); rr, psi, psir, om, omr, er = q['at'](xv)
    w = math.sqrt(nu*rr); tm = math.asin(min(1.0, ETA*w/rr)); th = np.linspace(-tm, tm, 2001); eta = rr*np.sin(th)/w
    E = np.exp(1j*np.outer(th, mv))
    P = lambda f, m: np.trapezoid(f*hf(m, eta/math.sqrt(2)), eta)
    w1 = E@om[1+K]; w2 = E@om[2+K]
    return P(w1, 0), P(w2, 1)
xs = np.arange(XA, XB+1e-9, DR); C = np.array([coeffs(r) for r in xs]); C1, C2 = C[:, 0], C[:, 1]
lamp = lambda k: (1-np.sqrt(1+4j*nu*k*Om))/(2*nu)
def D(Cv, lam):        # Cv' - lam Cv - Cv/(4x), derivative on the envelope
    env = Cv*np.exp(-lam*xs); return np.exp(lam*xs)*np.gradient(env, xs) - Cv/(4*xs)
nrm = lambda v: float(np.sqrt(np.sum(np.abs(v[1:-1])**2)))
best = None
for tag, cj in (('e^{+ikOt}', False), ('e^{-ikOt}', True)):
    l1, l2 = (np.conj(lamp(1)), np.conj(lamp(2))) if cj else (lamp(1), lamp(2))
    h1 = nrm(D(C1, l1))/nrm(np.gradient(C1, xs))
    print(f"convention {tag}: lam1={l1:.4e} lam2={l2:.4e}  k=1 homogeneous rel. residual {h1:.3e}")
    if best is None or h1 < best[0]: best = (h1, tag, l1, l2)
h1, tag, l1, l2 = best
growth = D(C1, l1)/C1; gfit = np.median(growth[1:-1].real)
print(f"-> using {tag}; k=1 extra growth (C1'/C1 - lam1 - 1/4x) median Re = {gfit:+.3e}, Im spread {np.ptp(growth[1:-1].imag):.2e}")
L = D(C2, l2)[1:-1]; v0 = (C1**2)[1:-1]; nL = float(np.linalg.norm(L))
print(f"||D2 C2|| = {nL:.3e}   ||C1^2|| = {np.linalg.norm(v0):.3e}")
print(" s     b_fit       rel.residual")
for s in (-2.0, 1.0):
    v = -s*v0; b = max(0.0, float(np.real(np.vdot(v, L)))/float(np.real(np.vdot(v, v))))
    print(f"{s:+.0f}   {b:.4e}   {np.linalg.norm(L-b*v)/nL:.4f}")
kap = np.vdot(v0, L)/np.vdot(v0, v0); rk = np.linalg.norm(L-kap*v0)/nL
sdir = -kap/abs(kap)
print(f"free: kappa={kap:.4e} |kappa|={abs(kap):.3e}  arg(-kappa)={np.angle(-kap)/np.pi:+.3f}pi  rel.residual {rk:.4f}"
      f"  -> s_eff direction {sdir:.3f}  ({'Galerkin -2 side' if sdir.real < 0 else '325 +1 side'}; "
      f"{'phase-locked' if rk < 0.5 else 'NOT slaved: neither real-s closure explains k=2'})")
# local (sliding 10-unit) kappa: is the coupling x-independent?
print(" x-window   arg(-kappa)/pi  |kappa|    rel.res")
for xa in np.arange(XA, XB-10+1e-9, 10.0):
    m = (xs[1:-1] >= xa) & (xs[1:-1] <= xa+10)
    if m.sum() < 4: continue
    k_ = np.vdot(v0[m], L[m])/np.vdot(v0[m], v0[m]); rr = np.linalg.norm(L[m]-k_*v0[m])/np.linalg.norm(L[m])
    print(f" [{xa:5.0f},{xa+10:5.0f}]  {np.angle(-k_)/np.pi:+.3f}        {abs(k_):.3e}  {rr:.3f}")
# ---------------- (2) k=1 trace near the outer boundary ----------------
print("\n(2) k=1 trace:   r     |c10|       phase/pi   dev_log|c|  dev_phase(rad)")
rs = np.arange(XA, XB+1e-9, 5.0); c1 = np.array([coeffs(r)[0] for r in rs])
lc = np.log(np.abs(c1)); ph = np.unwrap(np.angle(c1)); fit = rs <= XB-25
if fit.sum() >= 3:
    pa = np.polyfit(rs[fit], lc[fit], 1); pp = np.polyfit(rs[fit], ph[fit], 1)
    dl = lc-np.polyval(pa, rs); dp = ph-np.polyval(pp, rs)
else:
    pa = pp = (np.nan, np.nan); dl = dp = np.zeros_like(rs)
for r, c, a_, b_ in zip(rs, c1, dl, dp):
    print(f"            {r:6.1f}  {abs(c):.4e}  {np.angle(c)/np.pi:+.3f}     {a_:+.3f}       {b_:+.3f}")
print(f"smooth fit on [{XA:.0f},{XB-25:.0f}]: d log|c10|/dx = {pa[0]:+.3e} (expect ~ Re lam1 + growth = {l1.real+gfit:+.3e});"
      f" d phase/dx = {pp[0]:+.4f} (Im lam1 = {l1.imag:+.4f})")
sc = float(np.std(dl[fit])) if fit.sum() > 2 else 0.0
tail = (rs > XB-25)
flag = np.abs(dl[tail]).max() > max(3*sc, 0.1) or np.abs(dp[tail]).max() > 0.3
print(f"interior scatter of dev_log = {sc:.3f}; tail max |dev_log| = {np.abs(dl[tail]).max():.3f}, |dev_phase| = {np.abs(dp[tail]).max():.3f}")
print("BOUNDARY-LAYER ARTEFACT in the last strip: " + ("YES" if flag else "no"))
good = [r for r, a_, b_ in zip(rs, dl, dp) if abs(a_) <= max(3*sc, 0.1) and abs(b_) <= 0.3]
rec = max([r for r in good if r <= XB-15], default=None)
print(f"recommended street-trace radius: {rec}  (largest r <= R-15 still on the smooth fit)")
