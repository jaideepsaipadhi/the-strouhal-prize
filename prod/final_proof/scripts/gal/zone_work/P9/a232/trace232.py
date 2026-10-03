import os
"""232 item 1: trace norms of the k != 0 harmonics at r = R (outer edge of the orbit domain) and the exterior sups they give.
Per (k, m): psi_km(R), r psi_r, omega_km(R) = Q/R^2 (Q = r^2 omega = -(B + C - m^2 D), usup209 convention), omega_r(R), from the
EXACT arb element polynomials of gs_sup (values at xi = 1, radius carried).  Collar sups on [R - RHO, R] are sampled (IND).
Outputs per k (Wiener in m, all rigorous given the coefficients except the collar):
  P-route (production row A: exterior psi harmonic):  S1 = sum|m||psi_km|/R, S2 = sum|m|(|m|+1)|psi_km|/R^2
        sup_{r>=R}|U_k| <= sqrt2 S1,  sup_{r>=R}|grad U_k|_F <= 2 S2       (Lemma H)
  Q-route (exterior vorticity = uniform-Oseen extension, psi = harmonic + BS):
        M = sum|omega_km|, Gt = sum sqrt(|omega_r|^2 + m^2|omega|^2/R^2), Ut = sum sqrt(|psi_r|^2 + m^2|psi|^2/R^2),
        T0 = 2 pi R sqrt(sum|omega_km|^2) >= oint|omega_k|, T1 likewise for omega_r,
        mL1 = ||E_k||_1 (T0 + nu T1) + nu ||grad E_k||_1 T0,  BS = sqrt(M mL1/pi),  Usup = Ut + 2 BS            (Lemmas O, M, V)
        grad: Lemma G with rho: |grad U|_F <= M*/sqrt2 + sqrt2 (rho G* + (2/rho)(U* + rho M*)), * = max(exterior, collar)
usage: GAL_R=<R> OMP_NUM_THREADS=1 python3 trace232.py ORBIT.npz [RHO]   -> trace232_<orbit>.json   (< 2 min)"""
import sys, os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, SC); sys.path.insert(0, SC + '/gal')
ORB = sys.argv[1]; RHO = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
sys.argv = ['gs_sup', ORB]
import numpy as np
import gs_sup as G
from flint import arb
from kern232 import kern, nu
K, M, c, Bs = G.K, G.M, G.c, G.Bs
Om = float(np.load(ORB, allow_pickle=True)['x'][-1])
e = max(range(len(Bs.elems)), key=lambda i: Bs.elems[i][1])
if os.environ.get('TRACE232_ELEM', '').strip(): e = int(os.environ['TRACE232_ELEM']) % len(Bs.elems)   # v88: element select (resid340 graded); default = last
if e in set(getattr(Bs, 'enr_elems', ()) or ()):   # v90: arb element polys cannot carry e^{i kappa_k (r-a)} columns
    sys.exit("trace232: element %d is wave-enriched (GAL_ENRICH) -- arb polynomial trace not valid there; refusing" % e)
a, b = Bs.elems[e]; R = b
am, bh = (arb(a)+arb(b))/2, (arb(b)-arb(a))/2
pol = G.elem_polys(e); idx = [j for j, _ in pol]
rpol = [am, bh]; r2 = G.pmul(rpol, rpol)
def ev(p, x):   # arb poly in xi at float x -> (mid, rad) upper
    s = arb(0)
    for q, v in enumerate(p): s += v*arb(x)**q
    return float(s.mid()), float(s.rad())
def pdiff(p): return [v/bh for v in G.pder(p)]
XS = np.linspace(1 - 2*RHO/float(b - a), 1, 41) if RHO < float(b - a) else np.linspace(-1, 1, 41)
basis = {q: [] for q in ['D', 'C', 'Q', 'Qr']}
for j, ph in pol:
    d1 = pdiff(ph); d2 = pdiff(d1); rd1 = G.pmul(rpol, d1)
    B_ = G.pmul(r2, d2); C_ = rd1; D_ = ph
    basis['D'].append(D_); basis['C'].append(C_); basis['B'] = basis.get('B', []) + [B_]
cl = c[:, :, idx]                           # (2K+1, 2M+1, n_loc)
_ZM = None   # v93 ZONE_SPEC sec.8: per-element band M_e (Z token in checkpoint meta); bands clipped to M_e on this element
try:
    _zs = json.loads(str(np.load(ORB, allow_pickle=True)['meta'])).get('size'); _zs = _zs['spec'] if isinstance(_zs, dict) else _zs
    _zt = [t for t in str(_zs).split(',') if t.strip()[:1] == 'Z' and t.strip() != 'Z0']
except Exception:
    _zt = []
if _zt:
    _rd, _Min = float(_zt[0].strip()[1:].split(':')[0]), int(_zt[0].strip()[1:].split(':')[1])
    _ZM = _Min if float(b) <= _rd + 1e-9 else M
    cl = cl.copy(); cl[:, np.abs(np.arange(-M, M + 1)) > _ZM, :] = 0
    print(f"[trace232] zone r_d={_rd:g} M_in={_Min} M_out={M}: element {e} [{float(a):.3g},{float(b):.3g}] uses M_e={_ZM}")
def field(xv):
    """per (k,m): psi, r psi_r, r^2 omega (Q) and its r-derivative (float, value at xi = xv; error radius added)"""
    out = {}
    for q in ['D', 'C', 'B']:
        v = np.array([ev(p, xv) for p in basis[q]]); out[q] = (cl @ v[:, 0], np.abs(cl) @ v[:, 1])
    out['dB'] = None
    return out
def qr_poly():
    res = []
    for j in range(len(pol)):
        Pb, Pc, Pd = basis['B'][j], basis['C'][j], basis['D'][j]
        res.append((pdiff(Pb), pdiff(Pc), pdiff(Pd)))
    return res
dpolys = qr_poly()
mm = np.arange(-M, M+1)[None, :]
def at(xv):
    F = field(xv); r = float(am.mid()) + float(bh.mid())*xv
    dv = [tuple(ev(p, xv) for p in t) for t in dpolys]
    dB = cl @ np.array([t[0][0] for t in dv]); dC = cl @ np.array([t[1][0] for t in dv]); dD = cl @ np.array([t[2][0] for t in dv])
    er = sum(F[q][1] for q in 'DCB') + np.abs(cl) @ np.array([t[0][1] + t[1][1] + t[2][1] for t in dv])
    psi, rpsir, Bv = F['D'][0], F['C'][0], F['B'][0]
    Q = -(Bv + rpsir - mm**2*psi); Qr = -(dB + dC - mm**2*dD)
    om = Q/r**2; omr = Qr/r**2 - 2*Q/r**3
    return r, psi, rpsir/r, om, omr, er
_TR = os.environ.get('TRACE_R'); _XI = 1.0 if not _TR else (float(_TR) - float(am.mid()))/float(bh.mid())
r, psi, psir, om, omr, er = at(_XI)
if _TR: R = r; print(f'[trace232] TRACE_R={_TR}: reading at xi={_XI:.4f}, r={r:.3f}')
print(f"orbit {os.path.basename(ORB)}  R = {R}  Omega = {Om:.6f}  K = {K}  M = {M}  max rounding radius {er.max():.2e}")
col = [at(xv) for xv in XS]
res = []
print(" k   S1*sqrt2(P) 2*S2(P)    Ut        M         Gt        T0        T1       mL1       BS      Usup(Q)  gradF(Q)")
tot = dict(L0P=0, L1P=0, L0pP=0, L1pP=0, L0Q=0, L1Q=0, L0pQ=0, L1pQ=0)
for k in range(1, K+1):
    i = k + K; am_ = np.abs(mm[0])
    ps, pr, w, wr = psi[i], psir[i], om[i], omr[i]
    S1 = (am_*np.abs(ps)).sum()/R; S2 = (am_*(am_+1)*np.abs(ps)).sum()/R**2
    UP, GP = math.sqrt(2)*S1, 2*S2
    Ut = np.sqrt(np.abs(pr)**2 + (am_*np.abs(ps)/R)**2).sum(); Mw = np.abs(w).sum()
    Gt = np.sqrt(np.abs(wr)**2 + (am_*np.abs(w)/R)**2).sum()
    T0 = 2*math.pi*R*math.sqrt((np.abs(w)**2).sum()); T1 = 2*math.pi*R*math.sqrt((np.abs(wr)**2).sum())
    th = np.linspace(0, 2*np.pi, 8192, endpoint=False); ph = np.exp(1j*np.outer(th, mm[0]))
    T0g = float(np.abs(ph @ w).mean())*2*math.pi*R; T1g = float(np.abs(ph @ wr).mean())*2*math.pi*R   # IND quadrature
    kap, im, E1, G1, _ = kern(k, Om)
    mL1g = E1*(T0g + nu*T1g) + nu*G1*T0g; BSg = math.sqrt(Mw*mL1g/math.pi)
    mL1 = E1*(T0 + nu*T1) + nu*G1*T0; BS = math.sqrt(Mw*mL1/math.pi); Us = Ut + 2*BS
    # collar sups (IND sampling) on [R - RHO, R]
    cU = max(np.sqrt(np.abs(C[2][i])**2 + (am_*np.abs(C[1][i])/C[0])**2).sum() for C in col)
    cM = max(np.abs(C[3][i]).sum() for C in col)
    cG = max(np.sqrt(np.abs(C[4][i])**2 + (am_*np.abs(C[3][i])/C[0])**2).sum() for C in col)
    Ms, Gs, Uss = max(Mw, cM), max(Gt, cG), max(Us, cU)
    GQ = Ms/math.sqrt(2) + math.sqrt(2)*(RHO*Gs + (2/RHO)*(Uss + RHO*Ms))
    res.append(dict(k=k, UP=UP, GP=GP, Ut=Ut, M=Mw, Gt=Gt, T0=T0, T1=T1, kappa=kap, E1=E1, G1=G1, mL1=mL1, BS=BS, T0g=T0g, T1g=T1g, BSg=BSg, UQ=Us, GQ=GQ,
                    collar=dict(U=cU, M=cM, G=cG)))
    for key, v in [('L0P', UP), ('L1P', k*UP), ('L0pP', GP), ('L1pP', k*GP), ('L0Q', Us), ('L1Q', k*Us), ('L0pQ', GQ), ('L1pQ', k*GQ)]:
        tot[key] += 2*v          # k and -k (U_{-k} = conj U_k)
    print(f"{k:2d} {UP:.3e} {GP:.3e} {Ut:.3e} {Mw:.3e} {Gt:.3e} {T0:.3e} {T1:.3e} {mL1:.3e} {BS:.3e}/{BSg:.2e} {Us:.3e} {GQ:.3e}")
print("totals over k != 0 (both signs), exterior r >= R:", ' '.join(f"{a}={v:.4g}" for a, v in tot.items()))
_J = dict(orbit=ORB, R=R, Omega=Om, rho=RHO, per_k=res, totals=tot)
if _ZM is not None: _J['zone'] = {'in': dict(r_d=_rd, M=_Min), 'out': dict(M=M), 'elem': int(e), 'M_e': int(_ZM)}
json.dump(_J,
          open(os.path.join(HERE, f"trace232_{os.path.basename(ORB)[:-4]}.json"), 'w'), indent=1)
