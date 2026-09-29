"""rc_ring.py -- 112_RING_COUPLING.md: ring-transmission constants of the 105 parametrix, per harmonic k.
FLOAT, INDICATIVE (quadrature of kernel majorants; k != 0 kernel = 106's calibrated proxy).  ~2-4 min.

Blocks (105 Lemma 105-E, with the wake-corrected exterior reference L_w = L_ext + chi2 B_w, 112 Lemma 112-W):
  E_{c->e} y = [L,chi1]^psi u1 + p1 grad chi1          on S1=[rc',rc],  u1 = C(chi~1 y)   (core proxy: whole-plane Oseen,
                                                                                            data in 1<=r<=rb)
  E_{e->c} y = [L,chi2]^psi u2 + p2 grad chi2 + chi2(1-chi2) B_w u2   on S2=[r0,r0'], u2 = Xhat(chi~2 y), Xhat = X (1+chi2 B_w X)^-1
Pointwise (112 Lemma 112-C):  |[L,chi]^psi u| <= c_u|u| + c_g|grad u| + c_psi|psi|, psi gauge: mean zero on S in ds dtheta
  ||psi/r||_{L2(S)} <= P_l ||u||_{L2(S)},  ||(p-c)grad chi||_{L2(S)} <= (1.5/l) P_l ||grad p||_{L2(S)},  P_l = max(1, l/pi)
Operator norms: L2->L2 by the Schur test sqrt(R*C) (row/column integrals by the adaptive quadrature centred at the point);
  sup-weighted data classes (flux W^-2, Omega-class W^-1) -> L2(S) by the L2(S)-norm of the pointwise majorant.
usage: python3 rc_ring.py  [--quick]"""
import sys, json, time, numpy as np
from scipy.special import kve
NU = 2/65; A = 1/(2*NU); OM = 0.436271; DRAG = 1.36; LIFT = 0.2
QUICK = '--quick' in sys.argv
KS = [0, 1, 2, 4, 8, 16]
R1S = [20, 30, 50]; R2S = [100, 200, 1e3, 1e4]
LAYOUTS = {'equal': (0.2, 0.2, 0.2), 'wide': (0.3, 0.15, 0.1)}   # (ring, gap, mid) fractions of ln(R2/R1); 2 rings+2 gaps+mid = 1

def kern(z1, z2, k):
    """Oseen tensor (k=0 exact; k!=0 106 proxy): returns E=(E11,E12,E22), dE=(d1E11,d2E11,d1E12,d2E12,d1E22,d2E22)."""
    lam = 1j*OM*k; q = np.sqrt(A*A + lam/NU + 0j)
    r = np.hypot(z1, z2); c = z1/r; s = z2/r; w = q*r
    ex = np.exp(np.clip(A*z1 - (q*r).real, -700, 0))*np.exp(-1j*(q*r).imag)
    K0 = kve(0, w)*ex; K1 = kve(1, w)*ex
    G = K0/(2*np.pi*NU); gp = -q*K1/(2*np.pi*NU); gpp = q*q*(K0 + K1/w)/(2*np.pi*NU)
    G1 = A*G + gp*c; G2 = gp*s
    G11 = A*A*G + 2*A*gp*c + gpp*c*c + gp/r*s*s; G12 = A*gp*s + (gpp - gp/r)*c*s; G22 = gpp*s*s + gp/r*c*c
    P1 = c/(2*np.pi*r); P2 = s/(2*np.pi*r)
    P11 = (s*s - c*c)/(2*np.pi*r*r); P12 = -2*c*s/(2*np.pi*r*r); P22 = -P11
    if k == 0: sk = np.ones_like(r); skp = np.zeros_like(r)
    else:
        L = abs(lam); sk = np.minimum(1.0, 1/(L*r)); skp = np.where(L*r > 1, -1/(L*r*r), 0.0)
    E = (G - sk*P1 - NU*G1, -sk*P2 - NU*G2, sk*P1 + NU*G1)
    dE = (G1 - (sk*P11 + skp*c*P1) - NU*G11, G2 - (sk*P12 + skp*s*P1) - NU*G12,
          -(sk*P12 + skp*c*P2) - NU*G12, -(sk*P22 + skp*s*P2) - NU*G22,
          (sk*P11 + skp*c*P1) + NU*G11, (sk*P12 + skp*s*P1) + NU*G12)
    return E, dE

def frobE(E): return np.sqrt(abs(E[0])**2 + 2*abs(E[1])**2 + abs(E[2])**2)
def frobdE(d): return np.sqrt(abs(d[0])**2 + abs(d[1])**2 + 2*(abs(d[2])**2 + abs(d[3])**2) + abs(d[4])**2 + abs(d[5])**2)

def quad_grid(nr, nt):
    re = np.geomspace(1e-5, 3e5, nr + 1); rho = np.sqrt(re[1:]*re[:-1]); dr = np.diff(re)
    u = (np.arange(nt) + 0.5)/nt*2 - 1; du = 2/nt; Z1 = []; Z2 = []; WT = []
    for p, d in zip(rho, dr):
        wdt = min(np.pi, 3/np.sqrt(A*p + 1)); beta = max(1e-3, np.arcsinh(np.pi/(wdt/20)))
        th = np.pi*np.sinh(beta*u)/np.sinh(beta); dth = np.pi*beta*np.cosh(beta*u)/np.sinh(beta)*du
        Z1.append(p*np.cos(th)); Z2.append(p*np.sin(th)); WT.append(p*d*dth)
    return np.concatenate(Z1), np.concatenate(Z2), np.concatenate(WT)

QZ1, QZ2, QW = quad_grid(*( (150, 160) if QUICK else (220, 240) ))
QR = np.hypot(QZ1, QZ2)

def kernels(k):
    E, dE = kern(QZ1, QZ2, k); nE = frobE(E); nG = frobdE(dE)
    h = np.minimum(1e-3*QR, 1e-2); H2 = 0*QR
    for (e1, e2) in ((1, 0), (0, 1)):
        _, dp = kern(QZ1 + e1*h, QZ2 + e2*h, k); _, dm = kern(QZ1 - e1*h, QZ2 - e2*h, k)
        dd = [(a - b)/(2*h) for a, b in zip(dp, dm)]
        H2 = H2 + abs(dd[0])**2 + abs(dd[1])**2 + 2*(abs(dd[2])**2 + abs(dd[3])**2) + abs(dd[4])**2 + abs(dd[5])**2
    nH = np.sqrt(H2)
    P1 = 1/(2*np.pi*QR); P2 = np.sqrt(2)/(2*np.pi*QR**2); P3 = 4/(2*np.pi*QR**3)   # |grad Phi|,|grad^2 Phi|,|grad^3 Phi| (Frobenius)
    return dict(E=nE*QW, G=nG*QW, H=nH*QW, P2=P2*QW, P3=P3*QW)

def Wt(y1, y2):
    r = np.hypot(y1, y2); return np.sqrt((1 + r)*(1 + r - y1))

# ---- base-flow plug-in on radii (sup over theta): |U|, |grad U|, |U - e1|
def ubar_table(radii):
    th = np.linspace(0, np.pi, 181); out = {}
    for r in radii:
        x1 = r*np.cos(th); x2 = r*np.sin(th)
        E0, d0 = kern(x1, x2, 0); E1, d1 = kern(x1, x2, 1)
        dev = DRAG*np.sqrt(abs(E0[0])**2 + abs(E0[1])**2) + LIFT*np.sqrt(abs(E1[1])**2 + abs(E1[2])**2)
        # grad of column 1 of E0 (u1 = E11, u2 = E12): d1E11,d2E11,d1E12,d2E12
        gU = DRAG*np.sqrt(abs(d0[0])**2 + abs(d0[1])**2 + abs(d0[2])**2 + abs(d0[3])**2) + \
             LIFT*np.sqrt(abs(d1[2])**2 + abs(d1[3])**2 + abs(d1[4])**2 + abs(d1[5])**2)
        out[r] = (float(np.max(1 + dev)), float(np.max(gU)), float(np.max(dev)))
    return out

def coefs(r, rin, l, k, U, wake):
    """radial coefficient functions of Lemma 112-C on a log ring [rin, rin e^l] with smoothstep s(t)."""
    t = np.clip(np.log(r/rin)/l, 0, 1); s = 3*t*t - 2*t**3; s1 = 6*t*(1 - t); s2 = 6 - 12*t; s3 = -12.0
    Ub, gU, dev = U
    chr_ = s1/(l*r); chrr = (s2/l**2 - s1/l)/r**2; lap = s2/(l*l*r*r)
    H = np.sqrt(chrr**2 + (chr_/r)**2); dlap = abs(s3/l**3 - 2*s2/l**2)/r**3
    cu = 2*Ub*chr_ + NU*abs(lap) + 2*NU*H
    cg = (2 + np.sqrt(2))*NU*chr_
    if wake: cu = cu + s*(1 - s)*gU; cg = cg + s*(1 - s)*dev
    rcpsi = r*(abs(k)*OM*chr_ + Ub*H + gU*chr_ + NU*dlap)
    return cu, cg, rcpsi

class Ring:
    def __init__(self, rin, rout, k, Ufun, wake, nr=5, nt=9, wakeonly=False):
        self.rin, self.rout, self.l = rin, rout, np.log(rout/rin)
        self.Pl = max(1.0, self.l/np.pi); self.k = k; self.Ufun = Ufun; self.wake = wake
        e = np.geomspace(rin, rout, nr + 1); self.rs = np.sqrt(e[1:]*e[:-1]); self.drs = np.diff(e)
        self.ths = np.linspace(0, np.pi, nt); self.dth = np.pi/(nt - 1)
        self.C = [coefs(r, rin, self.l, k, Ufun(r), wake) for r in self.rs]
        if wakeonly:   # T_w = chi2 (1-chi_w) B_w u : |.| <= |grad U||u| + |U-e1||grad u|, no psi/pressure (112 Lemma 112-W)
            self.C = [(Ufun(r)[1], Ufun(r)[2], 0.0) for r in self.rs]
        self.supcg = max(c[1] for c in self.C); self.suprcpsi = max(c[2] for c in self.C)
        self.supchi = 1.5/(self.l*rin)
    def pts(self):
        for i, r in enumerate(self.rs):
            for j, t in enumerate(self.ths):
                wj = 0.5 if j in (0, len(self.ths) - 1) else 1.0
                yield i, r*np.cos(t), r*np.sin(t), 2*wj*self.dth*r*self.drs[i]   # area weight (both half planes)
    def cfun(self, rx):
        """coefficients at arbitrary radii (piecewise from nearest sample, conservative: max of neighbours)."""
        idx = np.clip(np.searchsorted(self.rs, rx), 0, len(self.rs) - 1)
        cu = np.array([c[0] for c in self.C]); cg = np.array([c[1] for c in self.C])
        cu2 = np.maximum(cu, np.roll(cu, 1)); cg2 = np.maximum(cg, np.roll(cg, 1))
        return cu2[idx], cg2[idx]

def schur(ring, K, lo, hi, nr=8, nt=9):
    """L2([lo,hi]) -> L2(ring): Schur bounds for kernel families. returns dict name->norm for
       'tot' (cu|E| + cg|gradE|), 'E' (|E|), 'P' (|grad^2 Phi|)."""
    Rt = Re = Rp = 0.0
    for i, x1, x2, _ in ring.pts():
        y1 = x1 - QZ1; y2 = x2 - QZ2; ry = np.hypot(y1, y2); m = (ry >= lo) & (ry <= hi) & (ry >= 1)
        cu, cg, _ = ring.C[i]
        sE = K['E'][m].sum(); sG = K['G'][m].sum(); sP = K['P2'][m].sum()
        Rt = max(Rt, cu*sE + cg*sG); Re = max(Re, sE); Rp = max(Rp, sP)
    Ct = Ce = Cp = 0.0
    e = np.geomspace(max(lo, 1), hi, nr); ths = np.linspace(0, np.pi, nt)
    for r in e:
        for t in ths:
            y1, y2 = r*np.cos(t), r*np.sin(t); x1 = y1 + QZ1; x2 = y2 + QZ2; rx = np.hypot(x1, x2)
            m = (rx >= ring.rin) & (rx <= ring.rout)
            if not m.any(): continue
            cu, cg = ring.cfun(rx[m])
            Ct = max(Ct, (cu*K['E'][m] + cg*K['G'][m]).sum()); Ce = max(Ce, K['E'][m].sum()); Cp = max(Cp, K['P2'][m].sum())
    return dict(tot=np.sqrt(Rt*Ct), E=np.sqrt(Re*Ce), P=np.sqrt(Rp*Cp))

def assemble_L2(ring, S, gapped, wakeonly=False, pratio=1.0):
    """pratio: harmonic-multipole gap factor of Lemma 112-P (rho_b/rho_c' for the core ring, rho_0'/rho_a for S2)."""
    if wakeonly: return S['tot']
    press = min(1.0, S['P'], pratio) if gapped else 1.0
    return S['tot'] + ring.suprcpsi*ring.Pl*S['E'] + 1.5/ring.l*ring.Pl*press

def pointwise(ring, K, lo, cls, nearhi=None, nearlo=None):
    """sup-weighted data on r>=lo (cls 'flux': W^-2, |gradE|,|grad^2E|,|grad^3Phi|; 'om': W^-1, |E|,|gradE|,|grad^2Phi|)
       -> L2(ring) norm of the commutator.  nearhi: data also on [ring.rin, lo) handled by the ungapped rules (112 §3.4)."""
    ku, kg, kp = ('G', 'H', 'P3') if cls == 'flux' else ('E', 'G', 'P2'); pw = 2 if cls == 'flux' else 1
    main = 0.0; uu = 0.0; pp = 0.0; nn = 0.0
    if nearlo is None: nearlo = ring.rin
    for i, x1, x2, dA in ring.pts():
        y1 = x1 - QZ1; y2 = x2 - QZ2; ry = np.hypot(y1, y2); wy = Wt(y1, y2)**(-pw)
        mf = (ry >= lo); Au = (K[ku][mf]*wy[mf]).sum(); Ag = (K[kg][mf]*wy[mf]).sum(); Ap = (K[kp][mf]*wy[mf]).sum()
        if nearhi is not None:
            mn = (ry >= nearlo) & (ry < lo)
            Au += (K[ku][mn]*wy[mn]).sum()                         # |gradE| (flux) / |E| (om) integrable
            if cls == 'om': Ag += (K['G'][mn]*wy[mn]).sum()          # |gradE| integrable
        cu, cg, _ = ring.C[i]
        main += (cu*Au + cg*Ag)**2*dA; uu += Au**2*dA; pp += Ap**2*dA
    out = np.sqrt(main) + ring.suprcpsi*ring.Pl*np.sqrt(uu) + 1.5/ring.l*ring.Pl*np.sqrt(pp)
    if getattr(ring, 'wo', False): out = np.sqrt(main)
    if nearhi is not None:   # ungapped CZ parts: ||W^-pw||_{L2([rin,lo])}
        rr = np.geomspace(nearlo, lo, 60); th = np.linspace(-np.pi, np.pi, 2001)
        Rg, Tg = np.meshgrid(rr, th, indexing='ij'); w = Wt(Rg*np.cos(Tg), Rg*np.sin(Tg))**(-2*pw)
        nrm = np.sqrt(np.trapezoid(np.trapezoid(w, th, axis=1)*rr, rr))
        if getattr(ring, 'wo', False):
            if cls == 'flux': out += ring.supcg/NU*nrm                      # grad u (symbol 1/nu); no pressure in T_w
        elif cls == 'flux': out += ring.supcg/NU*nrm + ring.supchi*nrm        # grad u (symbol 1/nu) and p (Riesz, c=0)
        else: out += 1.5/ring.l*ring.Pl*nrm                                   # grad p = Q m
    return out

def main():
    t0 = time.time(); res = {}
    radii_all = sorted(set(np.geomspace(20, 1e4, 40).round(3)))
    Utab = ubar_table(radii_all); ra = np.array(radii_all)
    def Ufun(r):
        j = min(np.searchsorted(ra, r), len(ra) - 1); jm = max(j - 1, 0)
        return tuple(max(Utab[ra[j]][i], Utab[ra[jm]][i]) for i in range(3))
    for k in (KS if not QUICK else [0, 1, 4]):
        K = kernels(k)
        for lay, (fr, fg, fm) in LAYOUTS.items():
            for R1 in R1S:
                for R2 in R2S:
                    L = np.log(R2/R1); q = lambda f: R1*np.exp(f*L)
                    r0, r0p = R1, q(fr); ra_, rb = q(fr + fg), q(fr + fg + fm); rcp, rc = q(fr + fg + fm + fg), R2
                    S1 = Ring(rcp, rc, k, Ufun, wake=False); S2 = Ring(r0, r0p, k, Ufun, wake=True)
                    a = assemble_L2(S1, schur(S1, K, 1, rb), True, pratio=rb/rcp)
                    a_p = assemble_L2(S1, schur(S1, K, r0, rb), True, pratio=rb/rcp)     # data where E_{e->c} lands (E^3 price)
                    b_loc = assemble_L2(S2, schur(S2, K, ra_, rc), True, pratio=r0p/ra_)
                    b_S1 = assemble_L2(S2, schur(S2, K, rcp, rc), True, pratio=r0p/rcp)
                    bn_loc = assemble_L2(S2, schur(S2, K, r0, rc), False)          # option A (chi_w = chi2): ungapped
                    b_flux = pointwise(S2, K, ra_, 'flux')
                    b_om = pointwise(S2, K, ra_, 'om') if k else 0.0
                    # option B (chi_w = 1 on r>=rb, 0 on r<=ra): wake remnant T_w on [r0, rb], data on r >= ra
                    Tw = Ring(r0, rb, k, Ufun, wake=False, nr=8, wakeonly=True); Tw.wo = True
                    cw_loc = assemble_L2(Tw, schur(Tw, K, ra_, rc), False, True)
                    cw_S1 = assemble_L2(Tw, schur(Tw, K, rcp, rc), True, True)
                    cw_flux = pointwise(Tw, K, 2*rb, 'flux', nearhi=True, nearlo=ra_)
                    cw_om = pointwise(Tw, K, 2*rb, 'om', nearhi=True, nearlo=ra_) if k else 0.0
                    row = dict(k=k, lay=lay, R1=R1, R2=R2, radii=[r0, r0p, ra_, rb, rcp, rc], ell=S1.l,
                               a=a, a_p=a_p, b_loc=b_loc, b_S1=b_S1, bn_loc=bn_loc, b_flux=b_flux, b_om=b_om,
                               cw_loc=cw_loc, cw_S1=cw_S1, cw_flux=cw_flux, cw_om=cw_om)
                    res[f"{k},{lay},{R1},{R2:g}"] = row
                    print(f"k={k:2d} {lay:5s} R1={R1:2d} R2={R2:6g} l={S1.l:5.2f} | a={a:9.3g} a_p={a_p:8.3g} | b_loc={b_loc:9.3g} b_S1={b_S1:9.3g} "
                          f"bn_loc={bn_loc:8.3g} | b_flux={b_flux:8.3g} b_om={b_om:8.3g} | cw loc/S1/flux/om {cw_loc:8.3g} {cw_S1:8.3g} {cw_flux:8.3g} {cw_om:8.3g} "
                          f"| loop0 {a*(b_S1+cw_S1):9.3g}", flush=True)
        print(f"-- k={k} done {time.time()-t0:.0f}s", flush=True)
    json.dump(res, open('rc_ring' + ('_quick' if QUICK else '') + '.json', 'w'), indent=0)
    print(f"total {time.time()-t0:.0f}s")

if __name__ == '__main__':
    main()
