"""k0n_loop.py -- 117_K0_CORE_NORM.md: the k = 0 ring loop Pi_c = ||XY||_{Y_c->Y_c} in WEIGHTED SUP core norms.
FLOAT, INDICATIVE (direct-sum quadrature of kernel majorants; core proxy C = whole-plane Oseen, as 112).  ~1-3 min/config.

Core data norm (k = 0):  ||y||_omega = sup_x omega(x)|y(x)|,  omega = W^2 (1+r)^beta ((1+r)/(1+s))^gam,  W^2 = (1+r)(1+s).
  beta = gam = 0 is exactly 12's FORCE-column weight (= the exterior k = 0 data weight on the overlap).
Loop (112 Lemma 112-L, w = 0):
  y on 1<=r<=rho_b  --E-->  u1,grad u1,p1 on S1  --> f1 = [L,chi1]^psi u1 + p1 grad chi1 (Lemma 112-C)
  f1 on S1          --E-->  u2,grad u2,p2 on [rho_0, rho_b] --> f2 = [L,chi2]^psi u2 + p2 grad chi2  (on S2)
                                                               + chi2(1-chi_w) B_w u2              (remnant, [rho_0,rho_b])
  Pi_c <= sup_x omega(x) m2(x),  m = pointwise majorants for |y| <= 1/omega (all steps are |kernel| integrals).
psi gauge (linear): psi(x) - psi(x*) with x* = (r_in, 0) of each ring; |psi(x)-psi(x*)| <= int_path m_u (arc at r_in, then radial).
pressure: p = grad Phi * f (whole plane, p -> 0 at infinity; no gauge constant), |p| <= int |grad Phi||f|.
usage: python3 k0n_loop.py [--quick] [R1,R2 ...]"""
import sys, json, time, numpy as np
from scipy.special import kve
sys.argv_saved = list(sys.argv); sys.argv = [sys.argv[0], '--quick']
import rc_ring as RC                      # coefs(), ubar_table(); import builds a small quad grid only
sys.argv = sys.argv_saved
NU = RC.NU; A = RC.A
QUICK = '--quick' in sys.argv
CFG = [tuple(float(v) for v in a.split(',')) for a in sys.argv[1:] if ',' in a] or \
      ([(20, 1e3), (20, 1e4)] if QUICK else [(20, 200), (20, 1e3), (50, 1e3), (20, 1e4), (50, 1e4)])
WEIGHTS = [(0, 0), (0.5, 0), (1, 0), (2, 0), (0, 0.5), (1, 0.5), (2, 0.5), (3, 0), (-0.5, 0)]   # (beta, gam)

def kmaj(z1, z2):
    """k = 0 Oseen tensor majorants: |E|_F, |grad E|_F, |grad Phi| (pressure kernel), real formulas of 110 §1."""
    r = np.hypot(z1, z2); r = np.maximum(r, 1e-12); c = z1/r; s = z2/r; w = A*r
    ex = np.exp(np.minimum(A*(z1 - r), 0.0))
    K0 = kve(0, w)*ex; K1 = kve(1, w)*ex
    G = K0/(2*np.pi*NU); gp = -A*K1/(2*np.pi*NU); gpp = A*A*(K0 + K1/w)/(2*np.pi*NU)
    G1 = A*G + gp*c; G2 = gp*s
    G11 = A*A*G + 2*A*gp*c + gpp*c*c + gp/r*s*s; G12 = A*gp*s + (gpp - gp/r)*c*s; G22 = gpp*s*s + gp/r*c*c
    P1 = c/(2*np.pi*r); P2 = s/(2*np.pi*r)
    P11 = (s*s - c*c)/(2*np.pi*r*r); P12 = -2*c*s/(2*np.pi*r*r); P22 = -P11
    E11 = G - P1 - NU*G1; E12 = -P2 - NU*G2; E22 = P1 + NU*G1
    nE = np.sqrt(E11**2 + 2*E12**2 + E22**2)
    d = (G1 - P11 - NU*G11, G2 - P12 - NU*G12, -P12 - NU*G12, -P22 - NU*G22, P11 + NU*G11, P12 + NU*G12)
    nG = np.sqrt(d[0]**2 + d[1]**2 + 2*(d[2]**2 + d[3]**2) + d[4]**2 + d[5]**2)
    return nE, nG, 1/(2*np.pi*r)

def thgrid(n, half=True, conc=(0.0,)):
    """theta nodes on [0,pi] (half) or [-pi,pi], concentrated near 0 and pi (wakes of target/source), with cell widths."""
    u = (np.arange(n) + 0.5)/n; b = 6.0
    t = 0.5*(1 + np.sinh(b*(2*u - 1))/np.sinh(b))          # dense at both ends of [0,1]
    th = np.pi*t; e = np.concatenate([[0], 0.5*(th[1:] + th[:-1]), [np.pi]]); dth = np.diff(e)
    if half: return th, dth
    return np.concatenate([-th[::-1], th]), np.concatenate([dth[::-1], dth])

def polar(rlo, rhi, nr, nt, half):
    e = np.geomspace(rlo, rhi, nr + 1); rs = np.sqrt(e[1:]*e[:-1]); drs = np.diff(e)
    th, dth = thgrid(nt, half)
    R, T = np.meshgrid(rs, th, indexing='ij'); dA = np.outer(rs*drs, dth)
    return rs, th, R, T, dA

def omega(x1, x2, beta, gam):
    r = np.hypot(x1, x2); s = r - x1
    return (1 + r)*(1 + s)*(1 + r)**beta*((1 + r)/(1 + s))**gam

def apply(tx1, tx2, sx1, sx2, sw, chunk=64):
    """M[t, :] = sum_s K(t - s) sw[s, :] for the three majorants; sw (ns, nw) nonnegative (area x source majorant)."""
    nt = len(tx1); nw = sw.shape[1]; out = [np.zeros((nt, nw)) for _ in range(3)]
    for i in range(0, nt, chunk):
        z1 = tx1[i:i+chunk, None] - sx1[None, :]; z2 = tx2[i:i+chunk, None] - sx2[None, :]
        for o, K in zip(out, kmaj(z1, z2)): o[i:i+chunk] = K @ sw
    return out

def psi_path(mu, rs, th, R0):
    """|psi - psi(x*)| majorant on a half-ring grid (rs x th), x* = (R0 = inner radius, 0): arc at R0 (use row 0, max with
    neighbours) then radial.  mu: (nr, nt, nw)."""
    nr, nt, nw = mu.shape
    th_e = np.concatenate([[0], 0.5*(th[1:] + th[:-1])])
    arc_m = np.maximum(mu[0], np.vstack([mu[0][:1], mu[0][:-1]]))          # conservative: max of node and previous
    arc = np.cumsum(arc_m*np.diff(np.concatenate([th_e, [np.pi]]))[:, None]*R0, axis=0)
    e = np.concatenate([[R0], 0.5*(rs[1:] + rs[:-1]), [rs[-1]]])
    rad = np.cumsum(np.maximum(mu, np.concatenate([mu[:1], mu[:-1]]))*np.diff(e)[:, None, None], axis=0)   # full cells: conservative
    return arc[None, :, :] + rad

def coef_arr(rs, rin, l, Ufun, wake=False):
    cu = []; cg = []; cpsi = []; chi = []
    for r in rs:
        a, b, c = RC.coefs(r, rin, l, 0, Ufun(r), wake); cu.append(a); cg.append(b); cpsi.append(c/r)
        t = np.clip(np.log(r/rin)/l, 0, 1); chi.append(6*t*(1 - t)/(l*r))
    return [np.array(v)[:, None, None] for v in (cu, cg, cpsi, chi)]

def run(R1, R2, lay=(0.2, 0.2, 0.2)):
    fr, fg, fm = lay; L = np.log(R2/R1); q = lambda f: R1*np.exp(f*L)
    r0, r0p = R1, q(fr); ra, rb = q(fr + fg), q(fr + fg + fm); rcp, rc = q(fr + fg + fm + fg), R2
    radii = sorted(set(np.geomspace(1, R2*1.01, 60).round(4)) | {r0, r0p, rb, rcp, rc})
    Ut = RC.ubar_table(radii); ra_ = np.array(radii)
    def Ufun(r):
        j = min(np.searchsorted(ra_, r), len(ra_) - 1); jm = max(j - 1, 0)
        return tuple(max(Ut[ra_[j]][i], Ut[ra_[jm]][i]) for i in range(3))
    nD, tD, n1, t1, n2, t2 = (30, 300, 6, 400, 16, 240) if QUICK else (44, 450, 8, 800, 22, 320)
    # sources: data disc 1 <= r <= rb (full circle)
    _, _, RD, TD, dAD = polar(1.0, rb, nD, tD, False)
    DX1, DX2 = (RD*np.cos(TD)).ravel(), (RD*np.sin(TD)).ravel(); dAD = dAD.ravel()
    Wg = np.stack([1/omega(DX1, DX2, b, g) for b, g in WEIGHTS], 1)*dAD[:, None]
    # step 1: S1 half ring
    rs1, th1, R_1, T_1, dA1 = polar(rcp, rc, n1, t1, True)
    X1, Y1 = (R_1*np.cos(T_1)).ravel(), (R_1*np.sin(T_1)).ravel()
    mu, mg, mp = apply(X1, Y1, DX1, DX2, Wg)
    sh = (n1, t1, len(WEIGHTS)); mu, mg, mp = mu.reshape(sh), mg.reshape(sh), mp.reshape(sh)
    mpsi = psi_path(mu, rs1, th1, rcp)
    l1 = np.log(rc/rcp); cu, cg, cps, chi = coef_arr(rs1, rcp, l1, Ufun)
    parts1 = dict(u=cu*mu, g=cg*mg, psi=cps*mpsi, p=chi*mp)
    m1 = sum(parts1.values())                                         # (n1, t1, nw) majorant of |f1|
    # step 2: sources = S1 full ring (mirror), targets [r0, rb] half disc
    S1x = np.concatenate([X1, X1]); S1y = np.concatenate([Y1, -Y1])
    sw = np.concatenate([(m1*dA1[:, :, None]).reshape(-1, len(WEIGHTS))]*2)
    rs2, th2, R_2, T_2, _ = polar(r0, rb, n2, t2, True)
    X2, Y2 = (R_2*np.cos(T_2)).ravel(), (R_2*np.sin(T_2)).ravel()
    nu_, ng_, np_ = apply(X2, Y2, S1x, S1y, sw)
    sh2 = (n2, t2, len(WEIGHTS)); nu_, ng_, np_ = nu_.reshape(sh2), ng_.reshape(sh2), np_.reshape(sh2)
    inS2 = rs2 <= r0p
    l2 = np.log(r0p/r0)
    cu2, cg2, cps2, chi2 = coef_arr(rs2[inS2], r0, l2, Ufun)
    psi2 = psi_path(nu_[inS2], rs2[inS2], th2, r0)
    f2 = dict(u=cu2*nu_[inS2], g=cg2*ng_[inS2], psi=cps2*psi2, p=chi2*np_[inS2])
    # remnant chi2(1-chi_w)B_w u2 on [r0, rb]: |grad U||u| + |U - e1||grad u|
    gU = np.array([Ufun(r)[1] for r in rs2])[:, None, None]; dev = np.array([Ufun(r)[2] for r in rs2])[:, None, None]
    rem = gU*nu_ + dev*ng_
    out = {}
    for j, (b, g) in enumerate(WEIGHTS):
        om = omega(R_2*np.cos(T_2), R_2*np.sin(T_2), b, g)
        tot = rem[:, :, j].copy(); tot[inS2] += sum(v[:, :, j] for v in f2.values())
        Pi = float((om*tot).max())
        split = {kk: float((om[inS2]*v[:, :, j]).max()) for kk, v in f2.items()}
        split['rem'] = float((om*rem[:, :, j]).max())
        s1 = {kk: float((v[:, :, j]*dA1).sum()) for kk, v in parts1.items()}   # contributions to ||f1||_{L1(S1 half)}
        i0 = np.unravel_index(np.argmax(om*tot), om.shape)
        out[f"{b},{g}"] = dict(Pi=Pi, split2=split, f1_L1_half=s1, argmax=(float(rs2[i0[0]]), float(th2[i0[1]])))
    return dict(R1=R1, R2=R2, radii=[r0, r0p, ra, rb, rcp, rc], res=out)

def main():
    t0 = time.time(); allr = []
    for R1, R2 in CFG:
        o = run(R1, R2); allr.append(o)
        print(f"== (R1,R2)=({R1:g},{R2:g}) radii {np.round(o['radii'],1).tolist()}  [{time.time()-t0:.0f}s]", flush=True)
        for key, v in o['res'].items():
            s = v['split2']
            print(f"  (beta,gam)=({key:8s}) Pi_c={v['Pi']:9.3g} | S2 split u {s['u']:8.2g} g {s['g']:8.2g} psi {s['psi']:8.2g} "
                  f"p {s['p']:8.2g} rem {s['rem']:8.2g} | argmax r={v['argmax'][0]:.1f} th={v['argmax'][1]:.3f}", flush=True)
    json.dump(allr, open('k0n_loop' + ('_quick' if QUICK else '') + '.json', 'w'), indent=0)
    print(f"total {time.time()-t0:.0f}s")

if __name__ == '__main__':
    main()
