"""141: extrapolation of the measured truncation defects (res_embed.json / res_scaled.json) to target sizes.
Time: geometric fit through the two MEASURED defects (K=8 root -> K=16 test, K=16 root -> K=24 test).
Angle: Oseen-wake Gaussian model c_m ~ exp(-m^2 sig^2/2), sig(r) = f*sqrt(2 nu r)/r, f in [1, 2] (f fitted 1.6-2.1
       from the M=48 root's decaying range at r~17 and r~40; far elements r>56 are pre-asymptotic/flat at M=48).
Radius: Chebyshev tail of the street's travelling wave e^{i 2 pi k r/lambda} on an element of length h:
       |J_p(pi k h/lambda)|, amplitude a_k = measured |c|_k; calibrated so the model reproduces the measured p=10->14 defect."""
import json, os, numpy as np
from scipy.special import jv
D = os.path.dirname(os.path.abspath(__file__))
E = json.load(open(D + "/res_embed.json")); S = json.load(open(D + "/res_scaled.json")); SP = json.load(open(D + "/res_spectra.json"))
nu = 2/65.; Om = SP["pol_k16"]["Om"]; ck = np.array(SP["pol_k16"]["k"])
TGT = [3.4e-12, 1e-12]
out = {}
# ---- time
for tag, d8, d16, base in (("raw", E["pol_k8->16,10,48,16"]["outside"], E["pol_k16->16,10,48,24"]["outside"], 8.99e-11),
                           ("scaled", S["pol_k8->16,10,48,16"]["outside"], S["pol_k16->16,10,48,24"]["outside"], S["pol_k16->16,10,48,24"]["inside"])):
    q = (d16/d8)**(1/8.)
    dK = lambda K: d16*q**(K-16)
    need = {t: 16 + int(np.ceil(np.log(t/d16)/np.log(q))) for t in TGT}
    out["time_"+tag] = dict(d8=d8, d16=d16, q=q, root_residual=base, K16=dK(16), K28=dK(28), K_need=need)
    print("time[%s]: defect K=8 %.2e, K=16 %.2e, q=%.3f/harmonic; K=28 -> %.1e; K needed for %s: %s; (root residual itself %.1e)"
          % (tag, d8, d16, q, dK(28), TGT, need, base))
# ---- angle
C_ang = S["pol_k16->16,10,72,16"]["outside"]   # scaled defect at M=48 (far-ring dominated), amplitude of flat regime
for f in (1.0, 1.3, 1.6, 2.0):
    sig = f*np.sqrt(2*nu*100)/100
    dM = lambda M: C_ang*np.exp(-(M**2 - (1/sig)**2)*sig**2/2) if M > 1/sig else C_ang
    need = int(np.ceil(np.sqrt(2*np.log(C_ang/3.4e-12) + 1)/sig))
    out["angle_f%.1f" % f] = dict(sig=sig, M160=dM(160), M270=dM(270), M300=dM(300), M_need=need)
    print("angle f=%.1f sig(100)=%.4f: defect M=160 %.1e, M=270 %.1e, M=300 %.1e; M needed (3.4e-12) %d" % (f, sig, dM(160), dM(270), dM(300), need))
# ---- radius (uniform_geometric(16) mesh; far element h)
nodes = np.array(SP["pol_k16"]["nodes"]); h = np.diff(nodes)
meas10 = S["pol_k16->16,14,48,16"]["outside"]
for Uc in (0.88, 1.0):
    lam = 2*np.pi*Uc/Om
    def model(p):   # sum over k>=1 and elements of a_k |J_{p+1}(pi k h/lam)|
        return np.sqrt(sum((ck[k]*jv(p+1, np.pi*k*he/lam))**2 for k in range(1, len(ck)) for he in h))
    cal = meas10/model(10)
    res = {p: cal*model(p) for p in (10, 14, 20, 30, 40, 50, 60, 70)}
    pneed = next(p for p in range(10, 200) if cal*model(p) < 3.4e-12)
    out["radial_Uc%.2f" % Uc] = dict(lam=lam, cal=cal, by_p=res, p_need_uniform16=pneed)
    print("radial Uc=%.2f lam=%.1f cal=%.2g:" % (Uc, lam, cal), " ".join("p%d %.1e" % kv for kv in res.items()), "| p needed on 16 geom elems:", pneed)
json.dump(out, open(D + "/res_model.json", "w"), indent=1, default=str)
# ---- radial model applied to the doc80 layout (per-element p_e), same calibration
import sys; sys.path.insert(0, D + "/gal")
from gal_basis import RadialBasis
b80 = RadialBasis.from_layout("doc80", delta=None)
h80, p80 = np.diff(np.array(b80.nodes)), list(b80.p)
for Uc in (0.88, 1.0):
    lam = 2*np.pi*Uc/Om; cal = out["radial_Uc%.2f" % Uc]["cal"]
    def m80(dp=0, K=len(ck)-1):
        return cal*np.sqrt(sum((ck[k]*jv(pe+dp+1, np.pi*k*he/lam))**2 for k in range(1, K+1) for he, pe in zip(h80, p80)))
    worst = max(((cal*ck[k]*abs(jv(pe+1, np.pi*k*he/lam)), k, round(he, 2), pe) for k in range(1, len(ck)) for he, pe in zip(h80, p80)))
    out["radial80_Uc%.2f" % Uc] = dict(defect=m80(), worst=worst, sum_p=int(sum(p80)))
    print("doc80 radial (Uc=%.2f): model defect %.1e (k<=16 amplitudes), worst term %s, sum p %d" % (Uc, m80(), worst, sum(p80)))
json.dump(out, open(D + "/res_model.json", "w"), indent=1, default=str)
# ---- refined: region-dependent harmonic amplitudes a_k(r) measured on pol_k16 (element groups), recalibrated
import gal_core as gc
from res_embed import load
size, c16, _ = load("pol_k16"); bb = gc._core_for(size).basis
own = np.array([bb.elem_of(j) for j in range(bb.n)]); K16 = 16
groups = [(0, 5), (6, 10), (11, 13), (14, 15)]
amp = [[float(np.sqrt(np.sum(abs(c16[K16+k][:, (own >= lo) & (own <= hi)])**2)*2)) for k in range(K16+1)] for lo, hi in groups]
gedge = [bb.nodes[lo] for lo, hi in groups] + [100.0]
def a_k(k, rmid):
    g = max(i for i in range(4) if gedge[i] <= rmid); return amp[g][k]
def model_mesh(nodes, ps, lam, dp=0):
    hs = np.diff(nodes); mids = 0.5*(np.array(nodes[:-1]) + np.array(nodes[1:]))
    terms = [(a_k(k, rm)*abs(jv(pe+dp+1, np.pi*k*he/lam)), k, round(float(rm), 1), pe) for k in range(1, K16+1) for he, pe, rm in zip(hs, ps, mids)]
    return np.sqrt(sum(t[0]**2 for t in terms)), max(terms)
for Uc in (0.88, 1.0):
    lam = 2*np.pi*Uc/Om
    cal = meas10/model_mesh(list(nodes), [10]*16, lam)[0]
    u = {p: cal*model_mesh(list(nodes), [p]*16, lam)[0] for p in (14, 20, 30, 40, 50, 60)}
    pneed = next(p for p in range(10, 300) if cal*model_mesh(list(nodes), [p]*16, lam)[0] < 3.4e-12)
    d80, w80 = model_mesh(list(b80.nodes), p80, lam)
    need_dp = next(dp for dp in range(0, 80) if cal*model_mesh(list(b80.nodes), p80, lam, dp)[0] < 3.4e-12)
    out["radialR_Uc%.2f" % Uc] = dict(cal=cal, uniform16=u, p_need_uniform16=pneed, doc80=cal*d80, doc80_worst=[cal*w80[0]]+list(w80[1:]), doc80_dp_need=need_dp)
    print("REFINED Uc=%.2f cal=%.2g uniform16:" % (Uc, cal), " ".join("p%d %.1e" % kv for kv in u.items()), "| p_need", pneed,
          "| doc80 %.1e worst(k,rmid,p)=%s | uniform dp on doc80 for 3.4e-12: %d" % (cal*d80, w80[1:], need_dp))
json.dump(out, open(D + "/res_model.json", "w"), indent=1, default=str)
