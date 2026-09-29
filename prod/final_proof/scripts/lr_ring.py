"""115 (lr_ring): ring constants of 112 re-split for the base-flow-carrying loop.  FLOAT / INDICATIVE.  ~1-2 min.
Reuses rc_ring.py (quadrature, rings, Schur tests, Lemma 112-C/Psi/P) unchanged, and adds:
  (1) split of the core->S1 constant a into a_G (transported Oseen part G of the kernel: heat/wake channel) and
      a_P (Leray-potential part sk*grad Phi of the kernel + pressure term), so a <= a_G + a_P;
  (2) Lemma 112-Y applied: data support rho_b -> rho_b e^{l'} (l' = g1/2) and factor K_Y = 2 + (1.5/l')P_{l'};
  (3) the wake remnant cw_S1 with 111's u1bar-transport exterior reference: B_w = u2bar d2 + (.grad)Ubar, i.e.
      c_g = |u2bar - 0| instead of |Ubar - e1| (the (u1bar-1)d1 part now sits in Xhat);  b_S1 (S1 -> S2) unchanged
      (S1 -> S2 transport is upstream of the body, u1bar = 1 + O(F/(2 pi r)) there; see 115 §3).
  (4) a(data in r<=R_D), R_D = 10, 40: the constant that multiplies the near-core effective source (lr_near).
Configurations: equal layout, R1 in {20,30}, R2 in {1e3,1e4}, k in {1,2,4,16}."""
import sys, json, time, numpy as np, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.argv = [sys.argv[0]] + (['--quick'] if '--quick' in sys.argv else [])
import rc_ring as R
from scipy.special import kve

def kern_part(z1, z2, k, part):
    lam = 1j*R.OM*k; NU = R.NU; A = R.A; q = np.sqrt(A*A + lam/NU + 0j)
    r = np.hypot(z1, z2); c = z1/r; s = z2/r; w = q*r
    ex = np.exp(np.clip(A*z1 - (q*r).real, -700, 0))*np.exp(-1j*(q*r).imag)
    K0 = kve(0, w)*ex; K1 = kve(1, w)*ex
    G = K0/(2*np.pi*NU); gp = -q*K1/(2*np.pi*NU); gpp = q*q*(K0 + K1/w)/(2*np.pi*NU)
    G1 = A*G + gp*c; G2 = gp*s
    G11 = A*A*G + 2*A*gp*c + gpp*c*c + gp/r*s*s; G12 = A*gp*s + (gpp - gp/r)*c*s
    P1 = c/(2*np.pi*r); P2 = s/(2*np.pi*r)
    P11 = (s*s - c*c)/(2*np.pi*r*r); P12 = -2*c*s/(2*np.pi*r*r); P22 = -P11
    if k == 0: sk = np.ones_like(r); skp = np.zeros_like(r)
    else:
        L = abs(lam); sk = np.minimum(1.0, 1/(L*r)); skp = np.where(L*r > 1, -1/(L*r*r), 0.0)
    g = 1.0 if part == 'G' else 0.0; p = 1.0 if part == 'P' else 0.0
    E = (g*(G - NU*G1) - p*sk*P1, -p*sk*P2 - g*NU*G2, p*sk*P1 + g*NU*G1)
    dE = (g*(G1 - NU*G11) - p*(sk*P11 + skp*c*P1), g*(G2 - NU*G12) - p*(sk*P12 + skp*s*P1),
          -p*(sk*P12 + skp*c*P2) - g*NU*G12, -p*(sk*P22 + skp*s*P2) - g*NU*(gpp*s*s + gp/r*c*c),
          p*(sk*P11 + skp*c*P1) + g*NU*G11, p*(sk*P12 + skp*s*P1) + g*NU*G12)
    return E, dE

def kernels_part(k, part):
    E, dE = kern_part(R.QZ1, R.QZ2, k, part)
    P2 = np.sqrt(2)/(2*np.pi*R.QR**2)
    return dict(E=R.frobE(E)*R.QW, G=R.frobdE(dE)*R.QW, P2=P2*R.QW)

def a_disk(S1, k, RD, rcp, ny=6, nty=12, nr=48, nth=4096):
    """L2(r<=RD) -> L2(S1) bound for the core->S1 commutator map, Hilbert-Schmidt in the source variable:
       <= |D|^{1/2} sup_{y in D} || c_u|E(.-y)| + c_g|grad E(.-y)| ||_{L2(S1)} + sup(r c_psi) P_l |D|^{1/2} sup_y ||E(.-y)||_{L2(S1)}
          + (1.5/l) P_l (RD/rho_c')   [pressure, Lemma 112-P(iii) with rho_b -> RD].  Fine ring quadrature (wake resolved)."""
    e = np.geomspace(S1.rin, S1.rout, nr + 1); rs = np.sqrt(e[1:]*e[:-1]); drs = np.diff(e)
    th = (np.arange(nth) + 0.5)/nth*2*np.pi - np.pi; dth = 2*np.pi/nth
    Rg, Tg = np.meshgrid(rs, th, indexing='ij'); W = (Rg*drs[:, None]*dth)
    X1 = Rg*np.cos(Tg); X2 = Rg*np.sin(Tg)
    cu, cg = S1.cfun(Rg.ravel()); cu = cu.reshape(Rg.shape); cg = cg.reshape(Rg.shape)
    best_t = best_e = 0.0
    for ry in np.linspace(0, RD, ny):
        for ty in (np.linspace(-np.pi, np.pi, nty, endpoint=False) if ry > 0 else [0.0]):
            y1, y2 = ry*np.cos(ty), ry*np.sin(ty)
            E, dE = R.kern(X1 - y1, X2 - y2, k); nE = R.frobE(E); nG = R.frobdE(dE)
            best_t = max(best_t, np.sqrt(np.sum(W*(cu*nE + cg*nG)**2))); best_e = max(best_e, np.sqrt(np.sum(W*nE**2)))
    area = np.sqrt(np.pi*RD*RD)
    return area*best_t + S1.suprcpsi*S1.Pl*area*best_e + 1.5/S1.l*S1.Pl*(RD/rcp)

def main():
    t0 = time.time(); out = {}
    radii_all = sorted(set(np.geomspace(20, 1e4, 40).round(3))); ra = np.array(radii_all)
    Utab = R.ubar_table(radii_all)
    # u2bar-only deviation for the 111 reference remnant
    th = np.linspace(0, np.pi, 181); U2tab = {}
    for r in radii_all:
        E0, _ = R.kern(r*np.cos(th), r*np.sin(th), 0); E1, _ = R.kern(r*np.cos(th), r*np.sin(th), 1)
        U2tab[r] = float(np.max(R.DRAG*abs(E0[1]) + R.LIFT*np.sqrt(abs(E1[1])**2 + abs(E1[2])**2)))
    def Ufun(r):
        j = min(np.searchsorted(ra, r), len(ra) - 1); jm = max(j - 1, 0)
        return tuple(max(Utab[ra[j]][i], Utab[ra[jm]][i]) for i in range(3))
    def Ufun111(r):
        j = min(np.searchsorted(ra, r), len(ra) - 1); jm = max(j - 1, 0); U = Ufun(r)
        return (U[0], U[1], max(U2tab[ra[j]], U2tab[ra[jm]]))
    for k in (1, 2, 4, 16):
        KG = kernels_part(k, 'G'); KP = kernels_part(k, 'P'); K = R.kernels(k)
        for R1 in (20, 30):
            for R2 in (1e3, 1e4):
                L = np.log(R2/R1); q = lambda f: R1*np.exp(f*L)
                r0, r0p, ra_, rb, rcp, rc = R1, q(.2), q(.4), q(.6), q(.8), R2
                lp = 0.1*L; KY = 2 + 1.5/lp*max(1.0, lp/np.pi); rbY = rb*np.exp(lp)
                S1 = R.Ring(rcp, rc, k, Ufun, wake=False); S2 = R.Ring(r0, r0p, k, Ufun, wake=True)
                row = dict(k=k, R1=R1, R2=R2, radii=[r0, r0p, ra_, rb, rcp, rc], KY=KY, lp=lp)
                for tag, rbb in (('', rb), ('Y', rbY)):
                    SG = R.schur(S1, KG, 1, rbb); SP = R.schur(S1, KP, 1, rbb); Sf = R.schur(S1, K, 1, rbb)
                    press = 1.5/S1.l*S1.Pl*min(1.0, Sf['P'], rbb/rcp)
                    row['aG' + tag] = SG['tot'] + S1.suprcpsi*S1.Pl*SG['E']
                    row['aP' + tag] = SP['tot'] + S1.suprcpsi*S1.Pl*SP['E'] + press
                    row['a' + tag] = R.assemble_L2(S1, Sf, True, pratio=rbb/rcp)
                    row['press' + tag] = press
                for RD in (10.0, 40.0):   # data confined to the FD near-core disk r <= R_D (the effective source B u lives there)
                    row[f'aD{RD:g}'] = a_disk(S1, k, RD, rcp)
                row['b_S1'] = R.assemble_L2(S2, R.schur(S2, K, rcp, rc), True, pratio=r0p/rcp)
                Tw = R.Ring(r0, rb, k, Ufun, wake=False, nr=8, wakeonly=True); Tw.wo = True
                row['cw_S1_old'] = R.assemble_L2(Tw, R.schur(Tw, K, rcp, rc), True, True)
                Tw2 = R.Ring(r0, rb, k, Ufun111, wake=False, nr=8, wakeonly=True); Tw2.wo = True
                row['cw_S1_111'] = R.assemble_L2(Tw2, R.schur(Tw2, K, rcp, rc), True, True)
                out[f"{k},{R1},{R2:g}"] = row
                print(f"k={k:2d} R1={R1} R2={R2:6g} | a={row['a']:.3g} (aG={row['aG']:.3g} aP={row['aP']:.3g} press={row['press']:.3g}) "
                      f"| K_Y={KY:.2f} aY={row['aY']:.3g} (aG={row['aGY']:.3g} aP={row['aPY']:.3g}) | b_S1={row['b_S1']:.3g} "
                      f"cw_S1 old/111={row['cw_S1_old']:.3g}/{row['cw_S1_111']:.3g} | a(r<=10/40)={row['aD10']:.3g}/{row['aD40']:.3g}  [{time.time()-t0:.0f}s]", flush=True)
    json.dump(out, open(os.path.join(HERE, 'lr_ring.json'), 'w'), indent=0)

if __name__ == '__main__':
    main()
