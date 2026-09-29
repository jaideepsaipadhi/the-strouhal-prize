#!/usr/bin/env python3
"""78 §4 sanity check (float, random finite-dimensional blocks): the Schur gluing of core c against T^ = T (+) E with an
INEXACT core inverse C (R = I - C L_cc) gives
  (i)  I - A L = [[R + C L_cT Sig^-1 L_Tc R, 0], [-Sig^-1 L_Tc R, 0]]   (all columns t, g exactly 0),
  (ii) the block bounds of Sig^-1 through the Y-side loop rho^ = ||Sig_gt Sig_tt^-1|| ||Sig_tg Sig_gg^-1||:
       ||(Sig^-1)_tt|| <= g_T d, ||(Sig^-1)_tg|| <= g_T lY d, ||(Sig^-1)_gt|| <= Gam^ m^ d, ||(Sig^-1)_gg|| <= Gam^ d.
Run: python3 scripts/a4b_schur_check.py  (< 5 s).  Spectral norms; all identities hold for any norms."""
import numpy as np
rng = np.random.default_rng(78)
n = dict(c=12, t=9, g=7)
ok = True; used = 0
for trial in range(200):
    L = {}
    for a in 'ctg':
        for b in 'ctg':
            s = 3.0 if a == b else rng.uniform(0.05, 0.6)
            L[a+b] = (s*np.eye(n[a]) if a == b else 0) + rng.normal(size=(n[a], n[b]))*(0.3 if a == b else s/np.sqrt(n[b]))
    C = np.linalg.inv(L['cc']) + 1e-3*rng.normal(size=(n['c'], n['c']))       # inexact core inverse
    R = np.eye(n['c']) - C@L['cc']
    LcT = np.hstack([L['ct'], L['cg']]); LTc = np.vstack([L['tc'], L['gc']])
    LTT = np.block([[L['tt'], L['tg']], [L['gt'], L['gg']]])
    Sig = LTT - LTc@C@LcT
    Si = np.linalg.inv(Sig)
    AD = np.block([[C + C@LcT@Si@LTc@C, -C@LcT@Si], [-Si@LTc@C, Si]])
    LD = np.block([[L['cc'], LcT], [LTc, LTT]])
    E = np.eye(LD.shape[0]) - AD@LD
    nc = n['c']
    pred = np.block([[R + C@LcT@Si@LTc@R, np.zeros((nc, LTT.shape[0]))], [-Si@LTc@R, np.zeros((LTT.shape[0], LTT.shape[0]))]])
    err = np.abs(E - pred).max()
    colT = np.abs(E[:, nc:]).max()
    # block bounds
    nt = n['t']
    S_tt = Sig[:nt, :nt]; S_tg = Sig[:nt, nt:]; S_gt = Sig[nt:, :nt]; S_gg = Sig[nt:, nt:]
    nrm = lambda M: np.linalg.norm(M, 2)
    gT = nrm(np.linalg.inv(S_tt)); Gh = nrm(np.linalg.inv(S_gg))
    m_ = nrm(S_gt@np.linalg.inv(S_tt)); lY = nrm(S_tg@np.linalg.inv(S_gg))
    rho = m_*lY
    if rho >= 0.95: continue
    d = 1/(1-rho); used += 1
    b_tt, b_tg, b_gt, b_gg = nrm(Si[:nt, :nt]), nrm(Si[:nt, nt:]), nrm(Si[nt:, :nt]), nrm(Si[nt:, nt:])
    viol = [b_tt > gT*d*(1+1e-9), b_tg > gT*lY*d*(1+1e-9), b_gt > Gh*m_*d*(1+1e-9), b_gg > Gh*d*(1+1e-9)]
    if err > 1e-10 or colT > 1e-10 or any(viol):
        ok = False
        print("VIOLATION", trial, err, colT, viol)
print(f"identity (i) on 200 trials, block bounds (ii) on {used} trials with rho^ < 0.95:", "PASS" if ok else "FAIL")
