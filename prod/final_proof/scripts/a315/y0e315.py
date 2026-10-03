"""315 item 3: the FULL Omega-class part of Y0^e (302 sec.2) = pipeline part (rho_a <= r <= R_G) + exterior part (r > R_G),
in one script.  Supersedes y0e308.py (same residual code), with three changes (315 sec.2):
 (a) REPRESENTATIVE.  h_k := K*(g_k 1_{r>=rho_a}) on R^2 (whole-plane Biot-Savart), g_k = r_w,k/(ik), r_w = strong vorticity
     residual.  y0e308's Dirichlet-at-R_G field, zero-extended, jumps tangentially at R_G (grad m not in L^2(R^2)), so it
     cannot be added to an exterior piece; the whole-plane field has curl h_k = g_k on r >= rho_a (same as y0e308's) and
       O1 = ||grad h_k||_{L2(r>=rho_a)} <= ||grad h_k||_{L2(R^2)} = ||g_k 1_{r>=rho_a}||_{L2}       (Plancherel, exact)
          = ( ||r_w,k||_{L2(rho_a,R_G)}^2 + ||r_w,k||_{L2(r>R_G)}^2 )^{1/2} / k.
     Ring sups of h_k: inner part by the per-m whole-plane Green's function (stable A/B recursions, gauge psi_0(rho_a) = 0);
     outer part analytic: for |z| <= rho_b, sup|h_out| <= (1/2pi) R_G/(R_G-rho_b) sqrt(2pi/R_G) ||r^{1/2} r_w,k||_{L2(r>R_G)}/k,
     sup|psi_out|/r <= (rho_b/rho_a) x the same (gauge psi_out(0) = 0; its m = 0 part is identically 0 on the ring).
 (b) HARMONIC RANGE.  The residual has harmonics up to (2K, 2M) (quadratic term); y0e308 kept k <= K, |m| <= M only.  Here
     k = 1..2K, |m| <= 2M (aliasing-free: NT = 4K+4, NTH = 4M+4).
 (c) EXTERIOR.  x_ext := the Galerkin's own exterior continuation (gal_bc rows: exact linear Oseen exterior about e_1 per k).
     Then r_w,k = sum_j u_{k-j}.grad zeta_j - e_1.grad zeta_k on r > R_G, and
        ||r^b r_w,k||_{L2(r>R_G)} <= sum_{|j|,|k-j|<=K} S_{|k-j|} E^b_{|j|},   b = 0, 1/2,
     S_0 = dbar_ext := sup_{r>R_G}|u_0 - e_1|,  S_l = sup_{r>R_G}|u_l| (l != 0)       [INPUTS: OPEN / IND],
     E^0_j = ||grad zeta_j||_{L2(r>R_G)} EXACTLY from the R_G trace (energy identity, phi = 1):
        nu E^2 = (1/2) oint |zeta|^2 cos th R dth - nu Re oint conj(zeta) zeta_r R dth,
     E^{1/2}_j from the phi = r identity with ||zeta_j|| <= (E + sqrt(E^2 + 4 j Om nu |Im oint conj(zeta) zeta_r R|))/(2 j Om)
        (j != 0; the imaginary part of the phi = 1 identity), ||zeta_0||_{L2(r>R_G)} an INPUT (default: Oseen-wake IND value).
Y0e_Om/theta <= lam_Om sum_{k=1}^{2K} 2(1+k) [O1 + 14.011 O2a + 133.05 O2b]    (302 sec.2 cut coefficients, arb-closed).
FLOAT/IND: orbit residual and traces are float (as y0e308); the exterior chain is exact given its inputs.
usage: GAL_R=300 OMP_NUM_THREADS=1 NR=6000 CHUNK=100 python3 y0e315.py ORBIT.npz [--trace trace242.json] [--S 's1,s2,..'] [--dbar X]
       [--zeta0 X] [--D 1.47] [--out file.json]
  S_l default: trace242 json 'Usup' (Lemma S, frozen-x, wake region only: IND and PARTIAL - the street on U is OPEN).
  dbar default: Oseenlet 1.608232 D/sqrt(R_G-1) + 0.0633 (item-5 budget, 292).  Nothing defaults silently: the defaults are printed."""
import sys, os, json, math, argparse
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('orbit'); ap.add_argument('--trace'); ap.add_argument('--S'); ap.add_argument('--dbar', type=float)
ap.add_argument('--zeta0', type=float); ap.add_argument('--D', type=float, default=1.47); ap.add_argument('--out')
args = ap.parse_args(); ORB = args.orbit
Z = np.load(ORB, allow_pickle=True); meta = json.loads(str(Z['meta'])) if 'meta' in Z.files else {}
if 'R' in meta: os.environ.setdefault('GAL_R', str(meta['R']))
if 'GAL_R' in os.environ and 'R' in meta and abs(float(os.environ['GAL_R']) - float(meta['R'])) > 1e-9:
    sys.exit("y0e315: GAL_R %s != meta R %s" % (os.environ['GAL_R'], meta['R']))
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE); sys.path.insert(0, SC); sys.path.insert(0, SC + '/gal')
import gal_core as gc, gal_fourier as gf, gal_bc
size = gc.size_str(meta.get('size_spec') or meta.get('size'))
S_ = gc.parse_size(size); K, M = S_['K'], S_['M']; Bs = gc.make_basis(size); nu = gc.NU
x = Z['x']; c = gf.unpack(np.asarray(x[:-1]).reshape(-1, Bs.n), K, M, parity=-1); Om = float(x[-1])
RG = float(Bs.nodes[-1]) if hasattr(Bs, 'nodes') else float(os.environ['GAL_R'])
RA, RB = float(os.environ.get('RHO_A', 28.9)), float(os.environ.get('RHO_B', 34.7)); LAM = float(os.environ.get('LAM_OM', 0.4))
NR = int(os.environ.get('NR', 6000)); CH = int(os.environ.get('CHUNK', 100)); A1C, A2C = 14.011, 133.05
assert RB < RG
r = np.linspace(RA, RG, NR); hr = r[1] - r[0]; wq = np.full(NR, hr); wq[[0, -1]] = hr/2
K2, M2 = 2*K, 2*M; NT, NTH = 4*K + 4, 4*M + 4
kk = np.arange(-K, K + 1)[:, None, None]; mm = np.arange(-M, M + 1)[None, :, None]
mfull = np.arange(-M2, M2 + 1); am = np.abs(mfull).astype(float)
def phys(A):
    G = np.zeros((NT, NTH, A.shape[-1]), complex)
    for a, k in enumerate(range(-K, K + 1)): G[k % NT, [m % NTH for m in range(-M, M + 1)]] = A[a]
    return np.fft.ifft2(G, axes=(0, 1))*NT*NTH
def spec2(G):   # k = 1..2K, |m| <= 2M
    F = np.fft.fft2(G, axes=(0, 1))/(NT*NTH); out = np.zeros((K2, 2*M2 + 1, G.shape[-1]), complex)
    for k in range(1, K2 + 1): out[k - 1] = F[k % NT, [m % NTH for m in range(-M2, M2 + 1)]]
    return out
def fields(rc):
    R_ = rc[None, None, :]
    P = np.array([np.einsum('kmj,rj->kmr', c, Bs.eval(rc, d)) for d in range(5)])
    for d in range(5):
        g = gal_bc.psi_base_radial(rc, d); P[d, K, M + 1] += g/2j; P[d, K, M - 1] += -g/2j
    p0, p1, p2, p3, p4 = P
    Z0 = -(p2 + p1/R_ - mm**2*p0/R_**2)
    Z1 = -(p3 + p2/R_ - p1/R_**2 - mm**2*(p1/R_**2 - 2*p0/R_**3))
    Z2 = -(p4 + p3/R_ - 2*p2/R_**2 + 2*p1/R_**3 - mm**2*(p2/R_**2 - 4*p1/R_**3 + 6*p0/R_**4))
    return p0, p1, Z0, Z1, Z2
ring = np.where(r <= RB)[0]; nring = len(ring); ib = ring[-1]          # r[ib] = last grid point <= rho_b
rres = np.zeros(K2); gring = np.zeros((K2, 2*M2 + 1, nring), complex); Iout = np.zeros((K2, 2*M2 + 1), complex)
for i0 in range(0, NR, CH):
    rc = r[i0:i0 + CH]; R_ = rc[None, None, :]
    p0, p1, Z0, Z1, Z2 = fields(rc)
    LapZ = Z2 + Z1/R_ - mm**2*Z0/R_**2
    rw = spec2(phys(1j*mm*p0/R_)*phys(Z1) + phys(-p1)*phys(1j*mm*Z0)/R_)      # advection, all of (2K, 2M)
    lin = (1j*Om*kk*Z0 - nu*LapZ)[K + 1:]                                      # k = 1..K, |m| <= M
    rw[:K, M2 - M:M2 + M + 1] += lin
    w = wq[i0:i0 + CH]
    rres += np.sum(np.abs(rw)**2*rc*w, axis=(1, 2))
    g = rw/(1j*np.arange(1, K2 + 1))[:, None, None]
    sel = np.arange(i0, i0 + len(rc))
    inr = sel <= ib
    if inr.any(): gring[:, :, sel[inr]] = g[:, :, inr]           # ring = grid indices 0..ib
    # I_m = int_{s >= r_ib} (r_ib/s)^{|m|} g s ds  (trapezoid weights; the ring-internal part is done by the recursion below)
    ge = sel >= ib
    if ge.any():
        s = rc[ge]; ww = w[ge].copy()
        if sel[ge][0] == ib: ww[0] = hr/2
        Iout += np.einsum('kms,ms->km', g[:, :, ge], np.exp(-np.outer(am, np.log(s/r[ib])))*(s*ww)[None, :])
    print(f"  chunk r in [{rc[0]:.1f}, {rc[-1]:.1f}] done", flush=True)
# ring Green's function: psi_m = (A + B)/(2|m|), psi_m' = (B - A)/(2r);  m = 0: psi_0' = -A0/r, psi_0 = -(log r A0 - L0)
rr = r[:nring]
O2a_in = np.zeros(K2); O2b_in = np.zeros(K2)
for a in range(K2):
    gk = gring[a]                                     # (2M2+1, nring)
    A = np.zeros_like(gk); Bv = np.zeros_like(gk)
    for i in range(1, nring):                         # forward: A(r_i) = (r_{i-1}/r_i)^|m| A(r_{i-1}) + trapezoid
        q = np.exp(-am*math.log(rr[i]/rr[i - 1]))
        A[:, i] = q*A[:, i - 1] + 0.5*hr*(q*gk[:, i - 1]*rr[i - 1] + gk[:, i]*rr[i])
    Bv[:, -1] = Iout[a]
    for i in range(nring - 2, -1, -1):
        q = np.exp(-am*math.log(rr[i + 1]/rr[i]))
        Bv[:, i] = q*Bv[:, i + 1] + 0.5*hr*(gk[:, i]*rr[i] + q*gk[:, i + 1]*rr[i + 1])
    mz = (mfull == 0)
    psi = np.where(am[:, None] > 0, (A + Bv)/(2*np.maximum(am, 1)[:, None]), 0)
    dpsi = np.where(am[:, None] > 0, (Bv - A)/(2*rr[None, :]), 0)
    A0 = np.concatenate([[0], np.cumsum(0.5*hr*(gk[mz, 1:]*rr[1:] + gk[mz, :-1]*rr[:-1]))])
    L0 = np.concatenate([[0], np.cumsum(0.5*hr*(gk[mz, 1:]*rr[1:]*np.log(rr[1:]) + gk[mz, :-1]*rr[:-1]*np.log(rr[:-1])))])
    psi[mz] = -(np.log(rr)*A0 - L0); dpsi[mz] = -A0/rr
    hrr, hth = 1j*mfull[:, None]*psi/rr[None, :], -dpsi
    O2a_in[a] = float(np.sqrt(abs(hrr)**2 + abs(hth)**2).sum(0).max()); O2b_in[a] = float((abs(psi)/rr[None, :]).sum(0).max())
# ---------- exterior: traces at R_G, energy identities
p0, p1, Z0, Z1, Z2 = fields(np.array([RG]))
th = 2*np.pi*np.arange(NTH)/NTH; E0 = np.zeros(K + 1); Eh = np.zeros(K + 1); Zn = np.zeros(K + 1); diag = []
for j in range(0, K + 1):
    zt = np.exp(1j*np.outer(th, np.arange(-M, M + 1))) @ Z0[K + j, :, 0]; zr = np.exp(1j*np.outer(th, np.arange(-M, M + 1))) @ Z1[K + j, :, 0]
    dth = 2*np.pi/NTH
    Bc = float(np.sum(abs(zt)**2*np.cos(th))*dth*RG); Bf = complex(np.sum(np.conj(zt)*zr)*dth*RG); B0 = float(np.sum(abs(zt)**2)*dth*RG)
    e2 = (0.5*Bc - nu*Bf.real)/nu
    diag.append(dict(j=j, Bc=Bc, ReBf=Bf.real, ImBf=Bf.imag, B0=B0, E2=e2))
    if e2 < 0: print(f"WARNING j={j}: energy identity gives E^2 = {e2:.3e} < 0 (trace pair not a decaying exterior Oseen solution; DtN row residual?)")
    E0[j] = math.sqrt(max(e2, 0))
    if j > 0:
        Zn[j] = (E0[j] + math.sqrt(E0[j]**2 + 4*j*Om*nu*abs(Bf.imag)))/(2*j*Om)
    else:
        Zn[0] = args.zeta0 if args.zeta0 is not None else math.sqrt(args.D**2*math.sqrt(2*math.pi)/(8*math.pi*nu**1.5*math.sqrt(RG)))
    eh2 = ((0.5 + nu/(2*RG))*Zn[j]**2 + 0.5*RG*Bc - nu*RG*Bf.real + 0.5*nu*B0)/nu
    Eh[j] = math.sqrt(max(eh2, 0))
# S inputs
if args.S: Sl = [float(v) for v in args.S.split(',')]
elif args.trace:
    tr = json.load(open(args.trace)); Sl = [p['Usup'] for p in sorted(tr['per_k'], key=lambda p: p['k'])]
    if abs(float(tr['R']) - RG) > 1e-9: print(f"WARNING: trace R {tr['R']} != R_G {RG}")
else: Sl = None
dbar = args.dbar if args.dbar is not None else 1.608232*args.D/math.sqrt(RG - 1) + 0.0633
from flint import arb
fac_a = float(((arb(RG)/(arb(RG) - RB))*(2*arb.pi()/RG).sqrt()/(2*arb.pi())).upper())*(1 + 1e-12); fac_b = fac_a*RB/RA
rows = []; Yin = 0.0; Yfull = 0.0
for k in range(1, K2 + 1):
    nin = math.sqrt(2*math.pi*rres[k - 1])
    if Sl is not None and len(Sl) >= K:
        S = lambda l: dbar if l == 0 else (Sl[l - 1] if l <= len(Sl) else float('inf'))
        js = [j for j in range(k - K, K + 1) if abs(j) <= K and abs(k - j) <= K]
        n0 = sum(S(abs(k - j))*E0[abs(j)] for j in js); nh = sum(S(abs(k - j))*Eh[abs(j)] for j in js)
    else: n0 = nh = float('nan')
    O1in = nin/k; O1 = math.sqrt(nin**2 + n0**2)/k
    oa, ob = fac_a*nh/k, fac_b*nh/k
    cin = O1in + A1C*O2a_in[k - 1] + A2C*O2b_in[k - 1]; cfull = O1 + A1C*(O2a_in[k - 1] + oa) + A2C*(O2b_in[k - 1] + ob)
    Yin += 2*(1 + k)*cin; Yfull += 2*(1 + k)*cfull
    rows.append(dict(k=k, resid_in=nin, n0_out=n0, nhalf_out=nh, O1=O1, O2a=O2a_in[k - 1] + oa, O2b=O2b_in[k - 1] + ob, cost=cfull))
    print(f"k={k:3d} ||r_w,k||_in={nin:.3e} n0_out<={n0:.3e} n1/2_out<={nh:.3e}  O1={O1:.3e} O2a={O2a_in[k-1]:.3e}+{oa:.2e} O2b={O2b_in[k-1]:.3e}+{ob:.2e}  cost={cfull:.3e}", flush=True)
print(f"orbit {os.path.basename(ORB)} size {size} R_G={RG} Om={Om:.8f} ring [{RA},{RB}] lam_Om={LAM}  harmonics k<=2K={K2}, |m|<=2M={M2}")
print("exterior traces: E_j = ||grad zeta_j||_L2(r>R_G) =", ' '.join(f'{v:.3e}' for v in E0), "| E^1/2_j =", ' '.join(f'{v:.3e}' for v in Eh))
print(f"exterior inputs: dbar_ext = {dbar:.5f}{' (default: Oseenlet + 0.0633 budget)' if args.dbar is None else ''}; "
      f"||zeta_0|| = {Zn[0]:.4f}{' (default: Oseen-wake IND)' if args.zeta0 is None else ''}; S_l = {Sl if Sl is not None else 'MISSING -> exterior part not evaluated'}")
print(f"Y0e_Omega/theta: pipeline part (r<=R_G, whole-plane rep., k<=2K) <= {LAM*Yin:.4e};  FULL (incl. r>R_G) <= {LAM*Yfull:.4e}   [FLOAT/IND residual; S_l, dbar_ext: OPEN/IND inputs]")
out = args.out or os.path.join(HERE, 'y0e315_' + os.path.basename(ORB).replace('.npz', '') + '.json')
json.dump(dict(orbit=ORB, size=size, R_G=RG, Omega=Om, ring=[RA, RB], lam=LAM, dbar=dbar, S=Sl, zeta0=Zn[0], E=list(E0), Ehalf=list(Eh),
               trace_diag=diag, per_k=rows, Y_pipeline=LAM*Yin, Y_full=LAM*Yfull), open(out, 'w'), indent=1)
