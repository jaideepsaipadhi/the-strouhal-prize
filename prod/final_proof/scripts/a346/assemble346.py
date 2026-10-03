#!/usr/bin/env python3
"""assemble346.py -- the v82 Theorem-105 assembly with the street<->A rows (T1-T4 of ASSEMBLY_V82 sec.2/3) REPLACED by the joint
(k=0 wake on x>=R0) x (street |k|<=K_c) block of ASSEMBLY_JOINT.md.  Inputs of assemble82.py are imported verbatim (exec of its input
section); the new inputs are the joint346 measurements (json in this dir).  Pure float => IND throughout.  Run: python3 assemble346.py
Joint theorem (ASSEMBLY_JOINT sec.3): Z1_A^J = z_A + E_AA + t E_AS,  S-row  E_SA/t + Z_Sigma <= s_max,
   b_J = b (1 + kappa_t),  kappa_t = kappa + t G_AS,  NK (group-A normalisation): (1 - Z1_A^J)^2 (1-eta) >= thr K_tr (1+kappa_t)^p, p in {1,2}.
   Equivalent Z1 against the UNCHANGED v82 budget: Z1_eff = 1 - (1 - Z1_A^J)/(1+kappa_t)^{p/2}  vs  Z1_max = 0.1327."""
import math, json, os
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(os.path.dirname(os.path.dirname(HERE)), 'assemble82.py')
ns = {}; exec(open(SRC).read().split('out = []')[0], ns); v, zmax = ns['v'], ns['zmax']
J = lambda f: json.load(open(os.path.join(HERE, f)))
jm = J('joint346_K3_n160_cn0.544.json')          # model point: exact c_N, K_c 3, n_c 160 (Jacobian at the 343 r280 solution)
out = []; P = out.append
thr0 = 4*v['b']*v['Z2_A']*v['Y_int']; BUD = zmax(thr0)
# ---- transfer: true O16/O17 (assembly T1/T2, A-norm) ; amplitude propagation r=280 -> R0=300 (traceprop346: A1 x 0.9399) ----
fprop = 0.939890610659838
sA = v['A1']/v['A1_305']
T1 = {'exact': v['Lip0S_305']*sA*v['cN_exact']/v['cN_model'], 'model': v['Lip0S_305']*sA}
T2 = {'diag': v['LS0_diag_305']*sA, 'Gcore': v['LS0_diag_305']*sA*v['G_core'], 'x6(305)': v['LS0_true_305']*sA}
sSig = jm['L_S0_Sigma']/jm['ell_S0']             # Schur vs plain street inverse on the O17 column (measured 1.045)
dir_ratio = jm['kappa']/jm['kappa_bound']         # direct A-block inflation / product bound (measured 0.637)
eAS = jm['Z_it_blocks']['AS']/jm['ell_0S']        # A-row cross defect per unit O16 (iterated Sloan)
eSA = jm['Z_it_blocks']['SA']/jm['ell_S0']        # S-row defect from A columns per unit O17
gAS = jm['G_joint_AS']/jm['ell_0S']               # ||(K^-1)_AS|| per unit O16
z_A = 0.0655                                      # v82 Z1 without the street (C1 + S3 + S4 allocations)
P(f"== joint (A x S) block, assemble346 ==\nbudget Z1_max = {BUD:.4f} (v82, thr {thr0:.4f}); z_A (A-internal, v82 subtotal) = {z_A}")
P(f"measured (joint346 K3 n160 c_N .544): ell_0S {jm['ell_0S']:.4f} ell_S0 {jm['ell_S0']:.4f} loop_norm {jm['loop_norm']:.4f} loop_rho {jm['loop_rho']:.2e} "
  f"kappa {jm['kappa']:.4f} (bound {jm['kappa_bound']:.4f}) s_Sigma {sSig:.4f} direct/bound {dir_ratio:.3f} eAS {eAS:.4f} eSA {eSA:.4f} gAS {gAS:.4f}")
import numpy as _np
_rsplit = lambda z: float(max(abs(_np.linalg.eigvals(_np.array([[z, 0.433], [1.10, v['q_r']]])))))   # 343 z_Kr .433, z_rK 1.10, q_r
ZS = {'K3 n240 (unconv.)': 0.494, 'K3 n320 (converging)': 0.216, 'K1 n480 (converging)': 0.0983, 'K1 n480 + SPLIT ifc': _rsplit(0.0983)}
SMAX = 0.95
OS = {'measured pipeline (ell_0S, ell_S0 at c_N .544)': (jm['ell_0S'], jm['ell_S0']),
      'v82 T1 exact x T2 diag': (T1['exact'], T2['diag']), 'v82 T1 exact x T2 Gcore': (T1['exact'], T2['Gcore']),
      'v82 T1 exact x T2 x6(305)': (T1['exact'], T2['x6(305)']), 'v82 T1 model x T2 diag': (T1['model'], T2['diag'])}
P(f"\nZ1_eff = 1-(1-Z1_A^J)/(1+kappa_t)^(p/2) vs budget {BUD:.4f};  kappa = direct (= {dir_ratio:.3f} x product bound); S-row target {SMAX}")
P(f"{'O16 x O17 source':48s} {'Z_Sigma':22s}  {'t':>6s} {'Z1_A^J':>7s} {'kappa_t':>7s} {'Z1eff p1':>9s} {'Z1eff p2':>9s}")
HEAD = {}
for on, (t1, t2) in OS.items():
    t1 *= fprop; t2 *= fprop
    for zn, zs in ZS.items():
        ESA = eSA*t2 + t2*sSig*z_A; EAS = eAS*t1; t = ESA/(SMAX-zs); Z1A = z_A + jm['Z_it_blocks']['AA'] + t*EAS
        kt = t1*t2*sSig*dir_ratio + t*gAS*t1; ze = [1-(1-Z1A)/(1+kt)**(p/2) for p in (1, 2)]; HEAD[(on, zn)] = (Z1A, kt, ze)
        P(f"{on:48s} {zn:22s}  {t:6.3f} {Z1A:7.4f} {kt:7.4f} {ze[0]:9.4f}{'*' if ze[0] >= BUD else ' '} {ze[1]:9.4f}{'*' if ze[1] >= BUD else ' '}")
P("(* = FAIL vs budget)")
P(f"\nv82 small-gain comparison (folded, exact c_N, diag): z_AS = 0.131 -> Z1 0.196 FAIL")
txt = "\n".join(out); print(txt); open(os.path.join(HERE, 'assemble346.log'), 'w').write(txt+"\n")
