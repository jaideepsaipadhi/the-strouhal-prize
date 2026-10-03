"""308 item 3: Omega-class part of Y0^e in the v66 norm n_Omega (302 sec.2), pipeline part (r in [rho_a, R_G]).
Residual (gal_core contract, velocity form mod gradients): F = Om d_tau u + zeta z^ x u + nu curl(zeta z^).
Its curl is the strong vorticity residual  r_w = Om d_tau zeta + u.grad zeta - nu Lap zeta,  zeta = -Lap psi_tot.
Omega-class representative (natural route, 302 sec.2): F_k = ik m_k mod gradients with curl m_k = r_w,k/(ik); take
m_k|_{[rho_a,R_G]} = grad^perp psi_h,  -Lap psi_h = r_w,k/(ik),  psi_h = 0 at rho_a and R_G (any choice is admissible
on the annulus; the curl-free remainder is a gradient).  Beyond R_G: Y-ext (OPEN), not computed here.
Per k >= 1 (x2 for -k):  O1 = ||grad h_k||_{L2(rho_a<=r<=R_G)},  O2a = sup_ring|h_k|,  O2b = sup_ring|psi_h|/r (Wiener in m)
  cost_k = O1 + 14.011*O2a + 133.05*O2b   (302 sec.2 cut coefficients, arb-closed);  Y0e_Om/theta <= lam_Om sum_k (1+k) cost_k
(l1 harmonic weights for all k: >= the l1/l2 split of 105, so an upper bound).  FLOAT/IND: strong residual from basis
derivatives d<=4 on a grid, FD Dirichlet solve; plumbing-level, not a certificate.
usage: GAL_R=300 OMP_NUM_THREADS=1 python3 y0e308.py ORBIT.npz [out.json]   env: RHO_A=28.9 RHO_B=34.7 LAM_OM=0.4 NR=6000"""
import sys, os, json, math
ORB = sys.argv[1]
import numpy as np
Z = np.load(ORB, allow_pickle=True); meta = json.loads(str(Z['meta'])) if 'meta' in Z.files else {}
if 'R' in meta: os.environ.setdefault('GAL_R', str(meta['R']))
if 'GAL_R' in os.environ and 'R' in meta and abs(float(os.environ['GAL_R']) - float(meta['R'])) > 1e-9:
    sys.exit("y0e308: GAL_R %s != meta R %s" % (os.environ['GAL_R'], meta['R']))
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE); sys.path.insert(0, SC); sys.path.insert(0, SC + '/gal')
import gal_core as gc, gal_fourier as gf, gal_bc
size = gc.size_str(meta.get('size_spec') or meta.get('size'))
S = gc.parse_size(size); K, M = S['K'], S['M']; Bs = gc.make_basis(size); nu = gc.NU
x = Z['x']; c = gf.unpack(np.asarray(x[:-1]).reshape(-1, Bs.n), K, M, parity=-1); Om = float(x[-1])
RG = float(Bs.nodes[-1]) if hasattr(Bs, 'nodes') else float(os.environ['GAL_R'])
RA, RB = float(os.environ.get('RHO_A', 28.9)), float(os.environ.get('RHO_B', 34.7)); LAM = float(os.environ.get('LAM_OM', 0.4))
NR = int(os.environ.get('NR', 6000)); A1C, A2C = 14.011, 133.05
assert RB < RG, "ring must lie inside the Galerkin domain"
r = np.linspace(RA, RG, NR); h = r[1] - r[0]
CH = int(os.environ.get('CHUNK', 200))      # radial chunking (production M ~ 600: memory ~ 5*(2K+1)(2M+1)*CH*16 B)
NT, NTH = 4*K+4, 4*M+4
kk = np.arange(-K, K+1)[:, None, None]; mm = np.arange(-M, M+1)[None, :, None]
def phys(A):  # (2K+1,2M+1,n) coeffs -> (NT,NTH,n) grid
    G = np.zeros((NT, NTH, A.shape[-1]), complex)
    for a, k in enumerate(range(-K, K+1)): G[k % NT, [m % NTH for m in range(-M, M+1)]] = A[a]
    return np.fft.ifft2(G, axes=(0, 1))*NT*NTH
def spec(G):
    F = np.fft.fft2(G, axes=(0, 1))/(NT*NTH); out = np.zeros((2*K+1, 2*M+1, G.shape[-1]), complex)
    for a, k in enumerate(range(-K, K+1)): out[a] = F[k % NT, [m % NTH for m in range(-M, M+1)]]
    return out
rw = np.zeros((K, 2*M+1, NR), complex)      # strong vorticity residual, k = 1..K only
for i0 in range(0, NR, CH):
    rc = r[i0:i0+CH]; R_ = rc[None, None, :]
    P = np.array([np.einsum('kmj,rj->kmr', c, Bs.eval(rc, d)) for d in range(5)])
    for d in range(5):
        g = gal_bc.psi_base_radial(rc, d); P[d, K, M+1] += g/2j; P[d, K, M-1] += -g/2j
    p0, p1, p2, p3, p4 = P
    Z0 = -(p2 + p1/R_ - mm**2*p0/R_**2)      # zeta = -Lap psi
    Z1 = -(p3 + p2/R_ - p1/R_**2 - mm**2*(p1/R_**2 - 2*p0/R_**3))
    Z2 = -(p4 + p3/R_ - 2*p2/R_**2 + 2*p1/R_**3 - mm**2*(p2/R_**2 - 4*p1/R_**3 + 6*p0/R_**4))
    LapZ = Z2 + Z1/R_ - mm**2*Z0/R_**2
    adv = spec(phys(1j*mm*p0/R_)*phys(Z1) + phys(-p1)*phys(1j*mm*Z0)/R_)
    rw[:, :, i0:i0+CH] = (1j*Om*kk*Z0 + adv - nu*LapZ)[K+1:]
# Dirichlet solve -Lap_m psi_h = q on [RA, RG], second-order FD (interior points)
from scipy.linalg import solve_banded
ri = r[1:-1]
def solve(q, m):
    ab = np.zeros((3, len(ri)), complex)
    ab[0, 1:] = -(1/h**2 + 1/(2*h*ri[:-1])); ab[1] = 2/h**2 + m*m/ri**2; ab[2, :-1] = -(1/h**2 - 1/(2*h*ri[1:]))
    s = np.zeros(len(r), complex); s[1:-1] = solve_banded((1, 1), ab, q[1:-1]); return s
ring = (r >= RA) & (r <= RB); w_r = np.full(NR, h); w_r[[0, -1]] = h/2
rows = []; tot = 0.0
for k in range(1, K+1):
    a = k - 1; g2 = 0.0; sup_h = np.zeros(ring.sum()); sup_p = np.zeros(ring.sum()); rres = 0.0
    for j, m in enumerate(range(-M, M+1)):
        q = rw[a, j]/(1j*k); rres += float(np.sum(np.abs(rw[a, j])**2*r*w_r))
        ps = solve(q, m); d1 = np.gradient(ps, h, edge_order=2); d2 = np.gradient(d1, h, edge_order=2)
        hr, ht = 1j*m*ps/r, -d1
        drhr = 1j*m*(d1/r - ps/r**2); drht = -d2
        e3 = (1j*m*hr - ht)/r; e4 = (1j*m*ht + hr)/r
        g2 += 2*math.pi*float(np.sum((abs(drhr)**2 + abs(drht)**2 + abs(e3)**2 + abs(e4)**2)*r*w_r))
        sup_h += np.sqrt(abs(hr[ring])**2 + abs(ht[ring])**2); sup_p += abs(ps[ring])/r[ring]
    O1, O2a, O2b = math.sqrt(g2), float(sup_h.max()), float(sup_p.max())
    cost = O1 + A1C*O2a + A2C*O2b; tot += 2*(1 + k)*cost
    rows.append(dict(k=k, resid_L2=math.sqrt(2*math.pi*rres), O1=O1, O2a=O2a, O2b=O2b, cost=cost))
    print(f"k={k:3d} ||r_w,k||={math.sqrt(2*math.pi*rres):.3e}  O1={O1:.3e} sup|h|={O2a:.3e} sup|psi_h|/r={O2b:.3e}  cost={cost:.3e}", flush=True)
Y = LAM*tot
print(f"orbit {os.path.basename(ORB)} size {size} R_G={RG} Om={Om:.8f}  ring [{RA},{RB}]  lam_Om={LAM}")
print(f"Y0e_Omega/theta (pipeline part, r<=R_G, l1 weights 1+|k|, x2 for -k) <= {Y:.4e}   [FLOAT/IND; + Y-ext beyond R_G OPEN]")
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'y0e308_' + os.path.basename(ORB).replace('.npz', '') + '.json')
json.dump(dict(orbit=ORB, size=size, R_G=RG, Omega=Om, ring=[RA, RB], lam=LAM, per_k=rows, Y0e_Om_per_theta=Y), open(out, 'w'), indent=1)
