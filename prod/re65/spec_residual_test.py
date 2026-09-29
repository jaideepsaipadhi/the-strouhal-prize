"""tiny tests for spec_residual (C1a). < 60 s CPU."""
import time, numpy as np, spec_residual as SR, spec2_residual as S2
from numpy.polynomial import chebyshev as Ch
t0 = time.time(); rng = np.random.default_rng(1)
G = SR.Metric(100.0)
L = G.L
print("delta poly deg %d, max|delta_poly - 0.25e^{-xi/2}| = %.1e, a(-1)=%.6f a(1)=%.6f, rE=%.1e" % (
    len(G.dcoef)-1, np.abs(Ch.chebval(np.linspace(-1,1,999), G.dcoef)-0.25*np.exp(-L*(np.linspace(-1,1,999)+1)/4)).max(),
    Ch.chebval(-1, G.acoef), Ch.chebval(1, G.acoef), G.rE))

def rnd(K, J, M, dec=0.5, sym=True):
    k = np.arange(-K, K+1)[:, None, None]; j = np.arange(J)[None, :, None]; m = np.arange(-M, M+1)[None, None, :]
    C = (rng.standard_normal((2*K+1, J, 2*M+1)) + 1j*rng.standard_normal((2*K+1, J, 2*M+1)))*dec**(abs(k)+j+abs(m))
    C = 0.5*(C + np.conj(C[::-1, :, ::-1]))           # real field
    if sym:
        sg = (-1.0)**np.arange(-K, K+1)
        C = 0.5*(C - C[:, :, ::-1]*sg[:, None, None])  # Fix(S), pseudoscalar
    return C

K, J, M = 1, 7, 4
Cp, Co = rnd(K, J, M), rnd(K, J, M); Om, Re = 0.375, 50.0
print("Fix(S) defect of inputs:", SR.fixS_defect(Cp), SR.fixS_defect(Co))
HF, HG, rF, rG, psi, om = SR.exact_residual(G, Cp, Co, Om, Re)
print("exact stage: HF shape", HF.shape, "HG", HG.shape, " t=%.1fs" % (time.time()-t0))
# T1: pointwise vs independent evaluator spec2 (float, direct formula)
xi = np.linspace(0.01, L-0.01, 7); ph = np.linspace(0.1, 6.2, 9); tt = np.array([0.0, 3.1, 7.7])
Fp, Fo = S2.evaluate(Cp, Co, Om, Re, L, xi, ph, tt, afun=G.afun_xi)
s = 2*xi/L - 1; a = Ch.chebval(s, G.acoef)[:, None, None]; Th3 = (1 - a*np.cos(ph)[None, :, None])**3
e2 = np.exp(2*xi)[:, None, None]
hf = SR.eval_field(HF.to_complex(), L, s, ph, Om*tt); hg = SR.eval_field(HG.to_complex(), L, s, ph, Om*tt)
Fo_mine = hf/(Re*L*L)/Th3/e2; Fp_mine = hg/(L*L)/Th3
print("T1 om-eq : max|mine - spec2| = %.2e  (max|Fom| = %.2e)" % (np.abs(Fo_mine-Fo).max(), np.abs(Fo).max()))
print("T1 psi-eq: max|mine - spec2| = %.2e  (max|G|   = %.2e)" % (np.abs(Fp_mine-Fp).max(), np.abs(Fp).max()))
print("T4 Fix(S) of residual HF: %.1e (rel to %.1e)" % (SR.fixS_defect(HF.to_complex()), np.abs(HF.to_complex()).max()))
# T2: known F.  H := Th^3 * g exactly  =>  F = e^{-2xi} g ; g = 1 and g = 1e-3 T_3(s) cos 5phi
for name, g in (("g=1", SR.scalar(1.0)),
                ("g=1e-3 T3(s)cos5phi", SR.DA.from_float(np.array([[[0]*5+[5e-4]+[0]*3+[5e-4]+[0]*5]*0 + [[0,0,0,1e-3]]]).reshape(1,4,1)))):
    if name != "g=1":
        c = np.zeros((1, 4, 11), complex); c[0, 3, 0] = c[0, 3, 10] = 0.5e-3; g = SR.DA.from_float(c)
    H = SR.mul(G.Th3, g)
    bw, _ = SR.weighted_sup_bound(G, H, np.zeros(1), 1.0, p=4, ncell=64)
    b, _ = SR.cell_sup_bound(G, H, np.zeros(1), 1.0, p=4, ns=64, nph=128, levels=8)
    print("   (Wiener-in-phi method for comparison: %.3e)" % bw[0])
    # true sup from closed form on a dense grid
    ss = np.cos(np.linspace(np.pi, 0, 3000)); pp = np.linspace(0, 2*np.pi, 4000, endpoint=False)
    xx = L*(ss+1)/2; r = np.exp(xx)[:, None]; aa = Ch.chebval(ss, G.acoef)[:, None]
    th = pp[None, :] - aa*np.sin(pp)[None, :]
    gv = 1.0 if name == "g=1" else 1e-3*np.cos(3*np.arccos(ss))[:, None]*np.cos(5*pp)[None, :]
    true = np.max(((1+r)*(1+r-r*np.cos(th)))**2*np.exp(-2*xx)[:, None]*np.abs(gv))
    print("T2 %-22s rigorous bound %.6e  true sup %.6e  ratio %.4f  %s" % (name, b[0], true, b[0]/true, "OK" if b[0] >= true else "FAIL"))
# T3: random field: rigorous bound >= dense sampled sup, per k
res = SR.residual_bound(Cp, Co, Om, Re, G=G, ncell=64, nph=128, levels=6, outer=True)
smp = SR.sampled_sup(G, res['HF'], Re*L*L, p=4)
print("T3 per-k rigorous Y(om) :", np.array2string(res['Y_om_k'], precision=3))
print("T3 per-k sampled sup    :", np.array2string(smp, precision=3), " ratio", np.array2string(res['Y_om_k']/smp, precision=3),
      "OK" if np.all(res['Y_om_k'] >= smp) else "FAIL")
smpG = SR.sampled_sup(G, res['HG'], L*L, p=4)
print("T3 psi-eq bound/sampled :", np.array2string(res['Y_psi_k']/smpG, precision=3), "OK" if np.all(res['Y_psi_k'] >= smpG) else "FAIL")
print("wall rows (exact) psi:", res['wall_psi_k'], " psi_xi:", res['wall_psixi_k'])
print("outer rows (float, NOT rigorous): psi %.2e om %.2e scalars" % (res['outer_psi_row'], res['outer_om_row']), res['scalar_rows'])
print("times: exact %.1fs bound %.1fs ; total %.1fs" % (res['t_exact'], res['t_bound'], time.time()-t0))

# T5: capped weight What^3 (ASM_YNORM, h=1): rigorous upper vs rigorous-free lower (true weight x |Q| at cell centres)
bc, lo = SR.cell_sup_bound(G, res['HF'], np.zeros(res['HF'].shape[0]), Re*L*L, p=3, cap=1.0, ns=64, nph=128, levels=8)
print("T5 capped What^3 upper/lower:", np.array2string(bc/lo, precision=3), "OK" if np.all(bc >= lo) else "FAIL")
print("total %.1fs" % (time.time()-t0))
