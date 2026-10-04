#!/usr/bin/env python3
"""143 (tail choice): per-mode tail Poincare / Level-2 / Q on T_perp (a-orthogonal complement of the core J) on
layout L80f, organised as the two-piece bound of Lemma 143-L (143 sec 3):

   sup_{T_perp,m} B/a  <=  S_V(m) + S_W(m),
   S_V = sup over V+ (-) J  (finite Ritz; V+ = J + all poly bubbles <= q_e + local triharmonic nodal space E),
   S_W = max_e w_e kappa_e(q_e, m),  kappa_e = sup{ b_e/a_e : bubble on e, a_e-orthogonal to bubbles <= q_e }.

B is each of: S2 (targets^2, b2), S0 (targets^4, b0), SGs (G_sym, b2), SGf ((2 G_sym)^2, b0);
Q_m = (SGs + sqrt(SGf))/nu, target 0.188 (71/89 formula, weighted-global form).
This script is the FLOAT PROTOTYPE (IND): S_V by 97's Ritz (V = poly nodal + bubbles <= q_e = p_e - 5 + Lt; E is
approximated by the rich poly space, Lt-converged per 97), kappa_e by a local Ritz on bubbles (q_e, q_e + X].
It also prints the rigorous closed-form angular kappa (71-T1 on one clamped element, mode m >= 4):
   kappa2_ang = ((m-1)/(m-3)) (b_e/m)^2,  kappa0_ang = kappa2_ang (b_e/(m-1))^2.
The arb version (tc_cert_arb.py) replaces both Ritz sups by PD certificates; see 143 sec 4.
Usage: OMP_NUM_THREADS=1 python3 scripts/tc_cert.py [m-list|all] [Lt] [X]  (~30 s/mode)"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tailsplit_core import Mode, weights, bub, elem_rows, orth, tgt
from tailsplit_layout_defs import lay
nu = 2/65
def Gs(b): return 5.5 if b <= 1.5 else 2.5 if b <= 4 else 0.6 if b <= 30 else 0.07

def local_kappa(a, b, m, q, X):
    """float sup of b2_e/a_e and b0_e/a_e over bubbles of Jacobi index in [q, q+X), a_e-orth to index < q."""
    rows = [elem_rows(('b', n), bub(n), a, b, m, 1.0) for n in range(q+X)]
    Ra = np.array([r[0] for r in rows]).T; R2 = np.array([r[1] for r in rows]).T; R0 = np.array([r[2] for r in rows]).T
    s = np.linalg.norm(Ra, axis=0); Ra, R2, R0 = Ra/s, R2/s, R0/s
    Q, Rr = np.linalg.qr(Ra)
    # coordinates y = Rr c; complement of first q columns = last X coords
    Z = np.linalg.solve(Rr, np.eye(q+X)[:, q:])
    k2 = np.linalg.svd(R2 @ Z, compute_uv=False)[0]**2
    k0 = np.linalg.svd(R0 @ Z, compute_uv=False)[0]**2
    return k2, k0

def run(m, Lt=16, X=24, name="L80f"):
    E, P, M = lay(name); ne = len(P)
    w2, w0 = weights(E)
    g = np.array([Gs(b) for b in E[1:]]); ws, wf = g, (2*g)**2
    t0 = time.time()
    md = Mode(E, P, M, m, Lt)
    NT = md.tail_basis("perp")
    b2 = md._elem(NT, "b2"); b0 = md._elem(NT, "b0")
    SV = dict(S2=md.sup(NT, w2, blocks=b2), S0=md.sup(NT, w0, blocks=b0),
              SGs=md.sup(NT, ws, blocks=b2), SGf=md.sup(NT, wf, blocks=b0))
    SW = dict(S2=0, S0=0, SGs=0, SGf=0); SWa = dict(S2=0, S0=0, SGs=0, SGf=0)
    for e in range(ne):
        a, b = E[e], E[e+1]; q = max(P[e]-5, 0) + Lt
        k2, k0 = local_kappa(a, b, m, q, X)
        if m >= 4:
            k2a = (m-1)/(m-3)*(b/m)**2; k0a = k2a*(b/(m-1))**2
        else:
            k2a = k0a = np.inf
        for key, w, kk, ka in (("S2", w2[e], k2, k2a), ("S0", w0[e], k0, k0a), ("SGs", ws[e], k2, k2a), ("SGf", wf[e], k0, k0a)):
            SW[key] = max(SW[key], w*kk); SWa[key] = max(SWa[key], w*min(kk, ka) if False else w*ka)
    tot = {k: SV[k] + SW[k] for k in SV}
    Qm = (tot["SGs"] + np.sqrt(tot["SGf"]))/nu; QV = (SV["SGs"] + np.sqrt(SV["SGf"]))/nu
    print(f"m={m:3d} nJ={int(md.inJ.sum())} nV={md.nc} | S_V: S2={SV['S2']:.4f} S0={SV['S0']:.4f} Q_V={QV:.4f}"
          f" | S_W(q=p-5+{Lt}, local Ritz X={X}): S2={SW['S2']:.2e} S0={SW['S0']:.2e} SGs*={SW['SGs']/nu:.2e}"
          f" | S_W angular(rig.): S2={SWa['S2']:.2e} | TOTAL S2={tot['S2']:.4f} S0={tot['S0']:.4f} Q_m={Qm:.4f} ({time.time()-t0:.0f}s)",
          flush=True)
    return tot, Qm

if __name__ == "__main__":
    E, P, M = lay("L80f")
    arg = sys.argv[1] if len(sys.argv) > 1 else "sample"
    Lt = int(sys.argv[2]) if len(sys.argv) > 2 else 16; X = int(sys.argv[3]) if len(sys.argv) > 3 else 24
    if arg == "all": ms = list(range(0, 604))
    elif arg == "sample": ms = [0, 81, 159, 202, 219, 264, 300, 408, 495, 603]
    else: ms = [int(x) for x in arg.split(",")]
    if os.environ.get("SHARD"):
        i, n = map(int, os.environ["SHARD"].split("/")); ms = ms[i::n]
    print(f"## tc_cert L80f P={P}\n## M={M}\n## Lt={Lt} X={X} ms={ms[:12]}{'...' if len(ms) > 12 else ''}", flush=True)
    worst = dict(S2=0, S0=0, Q=0)
    for m in ms:
        tot, Qm = run(m, Lt, X)
        worst["S2"] = max(worst["S2"], tot["S2"]); worst["S0"] = max(worst["S0"], tot["S0"]); worst["Q"] = max(worst["Q"], Qm)
    print(f"# worst over sampled m: S2={worst['S2']:.4f} S0={worst['S0']:.4f} Q_m={worst['Q']:.4f}  (m>603: 71-T1 gives Q=0.18770)")
