"""305 §5: table of the prototype runs + the CORRECTLY normalised NK threshold (street305.py's B_S line mixes G_core with the
diagonal-preconditioned Z2_S -- superseded here).  float => IND.
  Small-gain matrix (diag-preconditioned, Perron w):  M = [[0, z12], [cin+nT, qT+nT]],  r = rho(M)
  Bhat := ||L^{-1} D||_w  <=  max(Ghat/w_K, 1/w_T)/(1-r)          (D = block diagonal propagator; Ghat = ||(I-T_K)^{-1}||)
  Z2_S  = diag-preconditioned quadratic rows (perron283 street rows, already contain G_W(gam_k))
  NK:  4 Bhat Z2_S Y_w < 1,  Y_w := ||D^{-1} Y||_X  (residual of the street approximation, propagated by the DIAGONAL only)
  Lipschitz trace map Lambda = max(Gamma_core/w_K, 1/w_T)/(1-r)
usage: python3 summary305.py street305_K*.json"""
import sys, json, numpy as np
print(f"{'run':24s} {'Kc':>3s} {'amps':>5s} {'Gam':>6s} {'Ghat':>6s} {'|DN|':>5s} {'|DE|':>5s} {'z12':>6s} {'prod':>6s} {'cin+nT':>6s} {'qT+nT':>6s} {'r':>6s} {'Bhat':>8s} {'Z2S':>6s} {'Yw_max':>9s} {'LS0':>6s} {'loop.146':>8s} {'loop7.47':>8s}")
for f in sys.argv[1:]:
    d = json.load(open(f))
    if 'z12_direct' not in d: continue
    t = d['tail']; c = t['cin']+t['nT']; q = t['qT']+t['nT']; z = d['z12_direct']
    M = np.array([[0.0, z], [c, q]]); w, V = np.linalg.eig(M); i = np.argmax(abs(w)); r = abs(w[i])
    if r < 1:
        v = np.abs(V[:, i].real); v /= v.max(); B = max(d['Ghat_core']/v[0], 1/v[1])/(1-r); Ym = 1/(4*B*B*d['Z2_S'])   # 319 erratum: p(rho)=B Z2 rho^2 - rho + B Y_w  =>  4 B^2 Z2 Y_w < 1
    else: B = float('inf'); Ym = 0.0
    print(f"{f.split('/')[-1]:24s} {d['KC']:3d} {d.get('AMPS','trace')[:5]:>5s} {d['Gamma_core']:6.1f} {d['Ghat_core']:6.1f} {d['nonlocal_DinvN']:5.2f} {d['coupling_DinvE']:5.2f} "
          f"{z:6.3g} {d['smallgain_r_product']:6.3g} {c:6.3f} {q:6.3f} {r:6.3f} {B:8.3g} {d['Z2_S']:6.1f} {Ym:9.2e} {d['O17_LS0']:6.2f} {d['loop_cN0.146']:8.3f} {d['loop_cN7.47']:8.2f}")
