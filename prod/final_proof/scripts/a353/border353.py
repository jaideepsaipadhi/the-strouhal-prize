"""353: bordered (Schur/Woodbury) interface inversion -- measured core-side numbers + Z1 assembly.  numpy float => IND.
inputs: /tmp/claude-0/J353_{sym,ex}.npy (jdump353.py on r300_exact326.npz, 12,6,24,2), a326 sym326 D_k, a346 joint json.
usage: python3 border353.py"""
import json, numpy as np, os
H = os.path.dirname(os.path.abspath(__file__)); P = lambda *a: os.path.join(H, "..", *a)
Js = np.load("/tmp/claude-0/J353_sym.npy"); Je = np.load("/tmp/claude-0/J353_ex.npy"); N = Js.shape[0]
n2 = lambda A: float(np.linalg.norm(A, 2)); out = {}
D = Je - Js
sv = np.linalg.svd(D, compute_uv=False); r = int((sv > 1e-11 * sv[0]).sum())
out.update(N=N, D_norm=float(sv[0]), D_rank=r, D_sv_head=[float(s) for s in sv[:5]], D_sv_tail=[float(s) for s in sv[r-3:r+2]])
print("Delta = J_exact - J_symbol: ||.||2 %.4e  numerical rank %d / %d (border size)" % (sv[0], r, N))
Jsi = np.linalg.inv(Js); Jei = np.linalg.inv(Je)
out.update(Jsym_inv=n2(Jsi), Jex_inv=n2(Jei))
print("||J_sym^-1|| %.4g  ||J_ex^-1|| %.4g" % (out["Jsym_inv"], out["Jex_inv"]))
# (1) DtN-Jacobian defect if the core inverse with the numerical (symbol) DtN is used as approximate inverse of the exact one
Z_left = n2(Jsi @ D); Z_right = n2(D @ Jsi)
rows = np.where(np.abs(D).sum(1) > 0)[0]
out.update(Z_DtN_left=Z_left, Z_DtN_right=Z_right, D_rows=int(rows.size))
print("Z_DtN = ||I - J_sym^-1 J_ex|| %.4e   ||I - J_ex J_sym^-1|| %.4e   (nonzero rows of Delta: %d)" % (Z_left, Z_right, rows.size))
# (2) bordered inverse: Delta = U V^T (rank r), Schur S = I + V^T J_sym^-1 U, solved densely in float
U, s, Vt = np.linalg.svd(D); U = U[:, :r] * s[:r]; Vt = Vt[:r]
S = np.eye(r) + Vt @ Jsi @ U
Si = np.linalg.inv(S)
A_B = Jsi - Jsi @ U @ Si @ Vt @ Jsi
Z_B = n2(np.eye(N) - A_B @ Je)
out.update(Schur_size=r, Schur_inv=n2(Si), Schur_cond=float(np.linalg.cond(S)), Z_bordered=Z_B, A_B_norm=n2(A_B))
print("Schur S (%dx%d): ||S^-1|| %.4g  cond %.3g   bordered defect ||I - A_B J_ex|| %.3e   ||A_B|| %.4g" % (r, r, out["Schur_inv"], out["Schur_cond"], Z_B, out["A_B_norm"]))
# (3) a326 operator defect D_k = X_sym - X_exact on the trace (per unit trace), M=24 R=300
d = np.load(P("a326", "sym326_M24_R300_Om0.479.npz"))
out["DtN_op_rel"] = {int(k): float(np.linalg.norm(d["D%d" % k], 2)) for k in d["ks"]}
print("a326 ||D_k||_2 (trace map, abs):", out["DtN_op_rel"])
# (4) far side (a346) and Z1 assembly
j = json.load(open(P("a346", "joint346_K1_n480_cn0.544.json")))
t, l0S, base, budget, s_tgt = 0.105, 0.165, 0.108, 0.1327, 0.95
zfc, zcf = 0.151, 1.037                          # a349 k != 0 interface proxies (IND)
Sig_inv = 2.06                                   # a346 ||Sigma^-1|| (K3 n160 c_N .544)
SB_bound = Sig_inv / (1 - zfc * zcf)             # Neumann bound on the street part of the 730 border Schur
out.update(Sig_inv=Sig_inv, SB_street_bound=SB_bound)
for lab, Z in (("symbol DtN in border (no Woodbury)", Z_left), ("exact DtN, bordered (Woodbury)", Z_B)):
    Z1 = base + t * l0S * Z
    out["Z1_" + lab.split()[0]] = Z1
    print("%-38s Z1^DtN %.3e -> A-row Z1 %.4f vs %.4f (%s); S-row needs Z1^DtN + E_Sig(0.098) <= %.2f: %s"
          % (lab, Z, Z1, budget, "PASS" if Z1 < budget else "FAIL", s_tgt, "ok" if Z + 0.098 <= s_tgt else "FAIL"))
print("street part of joint border Schur: ||S_B^-1|| <= %.3f (Neumann, z_fc z_cf = %.3f)" % (SB_bound, zfc * zcf))
json.dump(out, open(os.path.join(H, "border353.json"), "w"), indent=1)
