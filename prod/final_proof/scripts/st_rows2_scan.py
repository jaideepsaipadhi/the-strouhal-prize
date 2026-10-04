# 49: scan of the three rows vs Lambda at given orbit sups (JSON inputs as st_rows.py, + "K_GP").
import sys, json, time
import st_rows2_arb as R
inp = json.load(open(sys.argv[1])); M = R.Model(json.load(open(sys.argv[2] if len(sys.argv) > 2 else "st_arb_sandbox.json")))
Ls = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else "117,220,300,500,700,1000,1500,2000,3000".split(","))]
rhos = (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5)
up = R.up
print("Lam | q_sup(rho) | q_b(rho) [in/out: g,K,V] | q_hol_k | q_hol0(rho) [cH cS osc] | e/C_BS (k<K_GP; worst k)")
for L in Ls:
    t = time.time()
    os_ = [R.rows(inp, M, rho=r, Lam=L, e_row=False) for r in rhos]
    bs = min(os_, key=lambda o: up(o["q_sup"])); bb = min(os_, key=lambda o: up(o["q_b"])); bh = min(os_, key=lambda o: up(o["q_hol0"]))
    oe = R.rows(inp, M, rho=float(bs["rho"].mid()), Lam=L, e_row=True)
    print("%5d | %.4f (%.2f) | %.4f (%.2f) [%.3f / %.2e %.2e %.2e] | %.3f | %.4f (%.2f) [%.3f %.3f %.3f] | %.3f %s  (%.0fs)" % (
        L, up(bs["q_sup"]), float(bs["rho"].mid()), up(bb["q_b"]), float(bb["rho"].mid()), up(bb["b_in"]),
        up(bb["b_out_grad"]), up(bb["b_out_K"]), up(bb["b_out_V"]), up(bb["q_hol_k"]),
        up(bh["q_hol0"]), float(bh["rho"].mid()), up(bh["hol0_cH"]), up(bh["hol0_cS"]), up(bh["hol0_osc"]),
        up(oe["e_row_per_CBS"]), oe["e_worst"], time.time() - t), flush=True)
