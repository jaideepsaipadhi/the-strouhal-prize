#!/usr/bin/env python3
"""assemble82.py -- Theorem-105 NK assembly table, v82 (2026-10-02).

Recomputes every number quoted in ASSEMBLY_V82.md from the scalar inputs below
(each input carries its source doc and status). Pure python float => every
DERIVED number is IND unless all its inputs are arb (then the arithmetic is
still float; marked 'float on arb').  Run:  python3 assemble82.py
NK condition (105 Thm 105-NK): (1 - Z0 - Z1)^2 > 2 Z2 Y0.
Group-A normalisation (291/341): (1 - Z1)^2 (1 - eta) >= thr * K_tr,
thr = 4 b Z2_A Y_int  =>  Z1_max = 1 - sqrt(thr K_tr / (1 - eta)).
"""
import math

# ---------------- inputs (value, status, source) ----------------
I = dict(
    # group A (item 4, route B)
    Z2_A=(1938.25228654, "float-on-arb", "a341/chain341_lam341.log (Lambda_w transferred)"),
    Z2_A_342band=(1881.1718, "float-on-arb", "a342/chain342_xv29.9_band.log"),
    Z2_A_r280=(1846.9107, "float-on-arb (Lambda not recomputed)", "a342/chain342_r280_xv37.2_rf.log"),
    loop_A=(0.889, "planning float on arb", "341 sec.3 (N3 loop, Lambda_w)"),
    b=(294.0, "IND (log-extrap Re 47.86; d3cert65 POD)", "291 sec.3"),
    Y_int=(3.3e-7, "stand-in", "291 sec.4 (C3 stand-in Y_A = K_tr*Y_int)"),
    lnB_margin=(0.075, "arb, conditional on a_U", "291 sec.1"),
    # item 5 (a_U)
    T_exact=(0.0026, "arb consts / IND c_N", "ledger v81 (au315 at A1 0.1127)"),
    T_mod=(0.0237, "arb consts / IND c_N", "ledger v81"),
    T_target=(0.0633, "margin choice (cap 0.0911)", "292/318"),
    # trace (clean radius)
    A1=(0.113, "IND (POD orbit, clean r=280)", "ledger v80, 343"),
    A1_305=(0.4975, "provisional (305 task input)", "305 header"),
    cN_exact=(0.544, "IND", "ledger v81 (r=280 exact-phase chain)"),
    cN_mod=(5.43, "IND", "ledger v81 (modulus chain)"),
    cN_model=(0.146, "MODEL", "305/324"),
    # street (305 / 343)
    Lip0S_305=(0.193, "IND", "305 sec.4.1 at A1 .4975, c_N .146"),
    LS0_diag_305=(3.1, "IND", "305 sec.4.2 (diagonal D^-1 only)"),
    LS0_true_305=(18.6, "IND", "305 sec.4.2 (true core inverse, x6)"),
    G_core=(2.86, "IND", "343 (resolved core K<=3, n240)"),
    Jinv=(276.0, "IND", "343"),
    B_omega=(9.10, "IND", "343 (fac 3.35)"),
    Z2_omega=(43.1, "IND", "343"),
    Y_omega=(5.9e-10, "IND (pipeline k<=3)", "343"),
    r_S_low=(0.70, "IND lower bound (plain W-sup split)", "343 sec.2 (z_Kr .433, z_rK 1.10)"),
    q_r=(0.020, "IND", "343 (tail quadratic)"),
    Z_K=(1.93, "IND, NOT converged (n_c 160/320)", "343"),
    # core / transparency (306/309/313/326)
    c1=(1.41259776637, "arb", "309/105 v67"),
    c_z=(12.8852, "arb", "249/295"),
    NA=(1153.7, "IND (coarse ckpt, Fix(S))", "326 (d)"),
    cS2=(12.0, "placeholder (closed form, arb owed)", "326 sec.3"),
    eps_K0=(0.05, "allocation (326 choice)", "326 sec.3"),
    sym_rel_k1=(1.04e-4, "IND", "326 (a) symbol remainder k=1 (removed by exact rows)"),
    Z1c_target=(3e-3, "requirement (75)", "105 sec.5.4"),
    item6=(0.0066210, "arb (structural)", "327 item 6"),
    # high-k / exterior
    xy_bandD=(1.6802, "arb inputs (m=0 DTN) + 286 cells", "344"),
    xy_gate=(2.0, "gate", "286/344"),
    Kstar_W2=(1.5175e6, "REDUCED float sweep", "309/295/316"),
    Kstar_W0=(2.3658e6, "REDUCED float sweep", "309/295/316"),
    dwee_tail_W2=(0.1476, "REDUCED", "294 O15 [v68 DTN]"),
    dwee_tail_W0=(0.1296, "REDUCED", "294 O15 [v68 DTN]"),
    # Omega column
    Gc=(302.574, "arb", "302 lomega.py"),
    Ge=(553.647, "arb", "302 lomega.py"),
)
v = {k: x[0] for k, x in I.items()}


def zmax(thr, Ktr=1.0, eta=0.0):
    x = thr * Ktr / (1 - eta)
    return 1 - math.sqrt(x) if x < 1 else float("nan")


out = []
P = out.append
P("== inputs ==")
for k, (val, st, src) in I.items():
    P(f"{k:16s} {val:<14.6g} [{st}]  <{src}>")

# ---------- budget ----------
P("\n== Z1 budget (group-A normalisation) ==")
for name, Z2 in [("341 Lambda_w", v["Z2_A"]), ("342 band", v["Z2_A_342band"]),
                 ("342 r280 rf", v["Z2_A_r280"]), ("user lo 1817", 1817.0), ("user hi 2092", 2092.0)]:
    thr = 4 * v["b"] * Z2 * v["Y_int"]
    P(f"{name:14s} Z2 {Z2:8.2f} thr {thr:.4f}  Z1_max(Ktr1,eta0) {zmax(thr):.4f}"
      f"  (eta .05: {zmax(thr,1,.05):.4f}; Ktr 1.1: {zmax(thr,1.1):.4f}; Ktr_max {1/thr:.3f})")
thr0 = 4 * v["b"] * v["Z2_A"] * v["Y_int"]
BUD = zmax(thr0)

# ---------- street <-> A (O16 / O17), rescaled to clean trace ----------
P("\n== street <-> A loop (O16 x O17), rescaled from 305 (linear in A1 and c_N) ==")
sA = v["A1"] / v["A1_305"]
Lip = {n: v["Lip0S_305"] * sA * v[c] / v["cN_model"] for n, c in
       [("model", "cN_model"), ("exact", "cN_exact"), ("modulus", "cN_mod")]}
LS0 = {"diag": v["LS0_diag_305"] * sA,
       "Gcore": v["LS0_diag_305"] * sA * min(6.0, v["G_core"]),
       "x6(305)": v["LS0_true_305"] * sA}
for n, x in Lip.items():
    P(f"Lip_0S[{n:7s}] = {x:.4f}")
for n, x in LS0.items():
    P(f"L_S0 [{n:7s}] = {x:.4f}")
rS = {"plain split r>=.70": v["r_S_low"],
      "interface folded, r=q_r+Z_K(.10 hyp)": v["q_r"] + 0.10}
P("Schur term z_AS = Lip_0S * L_S0 / (1 - r_S):")
zAS = {}
for rn, r in rS.items():
    for ln_, l in Lip.items():
        row = []
        for sn, s in LS0.items():
            z = l * s / (1 - r)
            zAS[(rn, ln_, sn)] = z
            row.append(f"{sn}:{z:.3f}")
        P(f"  [{rn:38s}] c_N {ln_:7s}: " + "  ".join(row))

# ---------- street block's own NK ----------
P("\n== street block NK (343 form: 4 B^2 Z2 Y < 1) ==")
thrS = 1 / (4 * v["B_omega"] ** 2 * v["Z2_omega"])
P(f"threshold Y_omega <= {thrS:.3e}; pipeline Y_omega {v['Y_omega']:.1e}; margin x{thrS/v['Y_omega']:.2e}"
  f"  (valid only if r_S < 1; Z_K+r_S >= {v['Z_K']+v['r_S_low']:.2f} now)")

# ---------- core transparency / K0 loop ----------
P("\n== core <-> exterior ring loop (117-T / 306 transparency) ==")
P(f"Pi_c(k) <= c_S2 * N_A * ||rho_h,k||_N ; amplification c_S2*N_A = {v['cS2']*v['NA']:.3e}")
P(f"requirement for allocation eps_K0={v['eps_K0']}: ||rho_h,0||_N <= {v['eps_K0']/(v['cS2']*v['NA']):.2e}"
  f"  (edge share /4: {v['eps_K0']/(4*v['cS2']*v['NA']):.2e}; 326: 8.7e-7)")
P(f"symbol rows (k!=0, rel 1e-4) would give Pi ~ {v['cS2']*v['NA']*v['sym_rel_k1']*5:.2f} per unit ||omega|| (FAILS) -> exact k!=0 tables mandatory")

# ---------- high-k / exterior gates ----------
P("\n== high-k / exterior gates (separate block conditions) ==")
P(f"band D x*y(120) = {v['xy_bandD']} <= {v['xy_gate']}  margin s = {math.sqrt(v['xy_gate']/v['xy_bandD']):.4f} (344 quotes 1.1052 on scale)")
P(f"Delta w_ee^tail = {v['dwee_tail_W2']} (W2) / {v['dwee_tail_W0']} (W0) at K* {v['Kstar_W2']:.4e}/{v['Kstar_W0']:.4e}")

# ---------- Omega column ----------
P("\n== Omega column ==")
P(f"L_Omega = theta*max({2*0.4*v['Gc']:.2f}, {2*0.4*v['Ge']:.2f}/theta_X)  (lambda_Omega=0.4 => 242.06/442.92, matches 302)")

# ---------- item 5 ----------
P("\n== item 5 (a_U, feeds ln B) ==")
P(f"T exact {v['T_exact']} / modulus {v['T_mod']} vs target {v['T_target']}: PASS x{v['T_target']/v['T_mod']:.2f} worst route")

# ---------- assembly ----------
P("\n== Z1 assembly vs budget ==")
P(f"budget Z1_max = {BUD:.4f} (341, Ktr 1, eta 0)")
items = [
    ("Z1_Mr folded (O1)", 0.0, "REDUCED"),
    ("item 6 (b') C_ag/C_mv -> ln B, not Z1", 0.0, "arb structural"),
    ("O4 row mismatch (rows certified 342; s=0 bin float)", 0.0, "POD"),
    ("Z1^c core certified defect (requirement 75)", v["Z1c_target"], "MISSING (certinv2 pod)"),
    ("k=0 transparency loop (allocation)", v["eps_K0"], "MISSING (orbit rho_h, N_A prod)"),
    ("k>=1 transparency loops (allocation, 1/4 of eps)", v["eps_K0"] / 4, "MISSING (exact tables, orbit)"),
    ("Omega remainder chi2 B_w zeta (into w_ee/A)", 0.0, "MISSING (zeta per k)"),
]
base = sum(x for _, x, _ in items)
for n, x, s in items:
    P(f"  {n:52s} {x:.4f}  [{s}]")
P(f"  subtotal without street = {base:.4f}; room left for z_AS = {BUD-base:.4f}")
for key in [("interface folded, r=q_r+Z_K(.10 hyp)", "exact", "diag"),
            ("interface folded, r=q_r+Z_K(.10 hyp)", "exact", "Gcore"),
            ("plain split r>=.70", "exact", "Gcore"),
            ("plain split r>=.70", "modulus", "x6(305)")]:
    tot = base + zAS[key]
    P(f"  + z_AS{key}: {zAS[key]:.3f} -> Z1 {tot:.3f} vs {BUD:.4f}: {'PASS' if tot < BUD else 'FAIL'}"
      f"  (NK lhs (1-Z1)^2 = {(1-tot)**2 if tot<1 else float('nan'):.4f} vs thr {thr0:.4f})")
best = min(zAS.values())
P(f"best-case z_AS over all scenarios = {best:.4f}")

txt = "\n".join(out)
print(txt)
open(__file__.replace(".py", ".log"), "w").write(txt + "\n")
