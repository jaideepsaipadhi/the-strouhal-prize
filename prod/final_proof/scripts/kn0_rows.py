# 99_KNONZERO_LIFT §3: C_TA(k), the SPLIT-norm aggregate, and the UNSCALED exterior Lip (Z2) rows, from the rigorous
# kernel bounds of kn0_kernel.json.  Bookkeeping PROVED (99 §3); x-bar plug-ins (vbar, G_A, C_grad) and Lambda_P are inputs.
# k = 0 uses the 66/79 float values (292.5, 188.6) -- the k = 0 kernel is not in this item.
# Usage: python3 kn0_rows.py [Lam] [K_E] [K_c]      (defaults 6.025, 290, 290; < 5 s)
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
Lam = float(sys.argv[1]) if len(sys.argv) > 1 else 6.025
KE = int(sys.argv[2]) if len(sys.argv) > 2 else 290
KC = int(sys.argv[3]) if len(sys.argv) > 3 else 290
nu = 2/65
vbar, G_A, C_grad = 0.25, 0.15, 10.0          # 66 plug-ins (P10-2)
SQ = math.sqrt(2) + 1
J = json.load(open(os.path.join(HERE, 'kn0_kernel.json')))
OM = J['Om']; Lh = J['Lh']
P = {int(k): v for k, v in J['P'].items()}
tab = {int(k): v for k, v in J['table'].items()}
KS = sorted(tab)
PSUP = J.get('Psup_ge290')
def Wmax(D): return math.sqrt((1 + D)*(1 + 2*D))

def LR(k):
    k = abs(k)
    if k == 0: return 292.5                    # 66 (float, k = 0 kernel)
    ki = max(x for x in KS if x <= k); t = tab[ki]
    Pk = P[k] if k in P and k < 290 else (PSUP if k >= 290 else P[k])
    return max(Wmax(t['Rn'])*Pk, t['far'])     # far_k monotone decreasing in k (majorant), Rn from sample ki
def LC(k):
    k = abs(k)
    if k == 0: return 188.6
    ki = max(x for x in KS if x <= k); t = tab[ki]
    return max(t['Lc98'], t['Lc99'])
def cta(k):       # route (ii), 79 §1.2
    comm = 1/Lam**2 + 2*nu/Lam + nu/(98*Lam**2)
    return Lh/Lam**2 + LR(k)*(comm + 2*vbar/Lam + G_A/Lam**2) + nu*LC(k)*SQ/Lam
def c_ct(k):
    if k == 0: return 0.0
    r1 = LR(k)*abs(k)/Lam**2
    r2 = (Lh/Lam**2 + LR(k)*(1/Lam + nu + 1/Lam**2 + 2*nu/Lam + nu/(98*Lam**2)) + nu*LC(k)*SQ/Lam)/OM
    return min(r1, r2)

if __name__ == "__main__":
    if PSUP is None:
        print("kn0_kernel.json lacks Psup_ge290 (rerun kn0_kernel.py)"); sys.exit(1)
    ks = np.arange(-KE + 1, KE)
    print(f"Lam_P = {Lam}, K_E = {KE}, K_c = {KC}, Om-bar = {OM}; Lambda_h <= {Lh:.4f} (arb); sup_(k>=290) P_k <= {PSUP:.5f}")
    print("\n[1] per-k (k != 0 RIGOROUS kernel bounds; x-bar plug-ins):  k | Lambda_R_bd | Lambda_c_bd | C_TA(k) | (1+k) C_TA(k)")
    for k in (0, 1, 2, 4, 8, 16, 32, 64, 128, 200, 256, 289):
        print(f"   {k:4d} | {LR(k):9.2f} | {LC(k):9.2f} | {cta(k):8.3f} | {(1+k)*cta(k):9.1f}")
    CTA = math.sqrt(sum(((1 + abs(k))*cta(k))**2 for k in ks))
    lowk = math.sqrt(sum(((1 + abs(k))*cta(k))**2 for k in ks if abs(k) <= 16))
    print(f"\n[2] C_TA (SPLIT: tail l2_k -> exterior l1(1+|k|), |k| < K_E) = {CTA:.4g}   (83 IND: 1.609e4);  |k|<=16 part {lowk:.3g}")
    supLR = max(LR(k) for k in range(KE, 3*KE))
    print(f"    sup_(k>=K_E) Lambda_R(k) <= {supLR:.3f}  (enters E_x; 78 used 26.8 'Plancherel, IND')")
    # ---- Lip rows (unscaled; divide by theta_T, theta_T^2 in the assembler)
    s99 = math.sqrt(99)
    bjt = 2*((1/Lam + C_grad/Lam**2) + (1/Lam + 1/Lam**2))/s99          # per unit Lambda_R (66)
    btt = 2*2**-0.5*Lam**-2*math.sqrt(1 + 3/Lam)
    SR = math.sqrt(sum(((1 + abs(k))*LR(k))**2 for k in ks))
    SH = max((1 + k)*LR(k) for k in range(KE, KE + KC))
    WK = math.sqrt(sum((1 + abs(k))**2 for k in np.arange(-KE + 1, KE)))
    jt_new = bjt*(SR + SH); jt_79 = bjt*292.5*WK
    ct_new = 2*math.sqrt(sum(((1 + abs(k))*c_ct(k))**2 for k in ks))
    TL = sum((1 + abs(k))*LR(k) for k in ks)
    TH = min(math.sqrt(sum(((1 + k)*LR(k))**2 for k in range(KE, 2*KE)))*math.sqrt(2),
             max((1 + k)*LR(k) for k in range(KE, 2*KE))*math.sqrt(2*KE - 1))
    tt_new = btt*(TL + TH); tt_79 = btt*292.5*WK**2
    print("\n[3] UNSCALED exterior Lip rows (coefficients of 1/theta_T, 1/theta_T^2):")
    print(f"    (J,t): per-unit {bjt:.4f} x (S_R {SR:.4g} + S_H {SH:.4g}) = {jt_new:.4g}     [79/83 bookkeeping: {jt_79:.4g}]")
    print(f"    (c,t): 2 (sum ((1+|k|) c_ct(k))^2)^1/2 = {ct_new:.4g}")
    print(f"    (J,t)+(c,t) = {jt_new + ct_new:.4g}   (83 IND: 6.0e5)")
    print(f"    (t,t): per-unit {btt:.4f} x (T_L {TL:.4g} + T_H {TH:.4g}) = {tt_new:.4g}     [79/83 bookkeeping: {tt_79:.4g}; 83 IND: 5.6e8]")
    print("    rows 7 (v,v), T1: 2 -> 2 C_alg = 3;  row 8 (c,v): 2 (h_Omega scalar);  exterior Lip(DF) <= 4.5   (12 Lemma Q', 83 Lemma 83-A)")
    json.dump(dict(Lam=Lam, KE=KE, KC=KC, C_TA=CTA, supLR_geKE=supLR, jt=jt_new, ct=ct_new, tt=tt_new,
                   per_k={str(k): dict(LR=LR(k), LC=LC(k), cta=cta(k)) for k in range(0, KE)}),
              open(os.path.join(HERE, 'kn0_rows.json'), 'w'), indent=1)
    print("-> kn0_rows.json")
