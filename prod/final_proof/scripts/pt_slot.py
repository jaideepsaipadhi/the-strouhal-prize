#!/usr/bin/env python3
"""103 -- P~ slot: (i) kappa_ext(m), the cost of the exact (Neumann, Q_N) pressure inverse on A = [98,99] when the collar
pressure is continued to 0 at r = 100 by the minimal-energy (harmonic) extension on [99,100];
(ii) Perron roots of the Z0 matrix with the P~ column structurally zero (103 Thm 1-2), with C_TA and E_x multiplied by
sqrt(1+kappa_ext^2) over the relevant mode ranges.  Imports r101_nk UNMODIFIED.  FLOAT (mpmath 40 digits for kappa).
Run: python3 scripts/pt_slot.py > scripts/pt_slot.log   (~1-3 min)
"""
import sys, os, math
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
mp.mp.dps = 40

def kappa_ext(m, r0=98, r1=99, r2=100):
    """sup ||grad E q||_{L2(r1<r<r2)} / ||grad q||_{L2(r0<r<r1)} over mode-m q, E = harmonic extension to 0 at r2.
    kappa^2 = -phi'(r1)/q'(r1), q harmonic with q'(r0)=0, q(r1)=1; phi harmonic with phi(r1)=1, phi(r2)=0."""
    if m == 0: return mp.mpf(0)     # gauge: circle mean of P~ at r1 is 0, so the m=0 trace vanishes
    m = mp.mpf(m); r0, r1, r2 = map(mp.mpf, (r0, r1, r2))
    # q = a r^m + b r^-m : q'(r0)=0 -> a r0^(m-1) = b r0^(-m-1) -> b = a r0^(2m)
    a = 1/(r1**m + r0**(2*m)*r1**(-m)); b = a*r0**(2*m)
    dq = m*(a*r1**(m-1) - b*r1**(-m-1))
    # phi = c r^m + d r^-m, phi(r2)=0 -> d = -c r2^(2m); phi(r1)=1
    c = 1/(r1**m - r2**(2*m)*r1**(-m)); d = -c*r2**(2*m)
    dphi = m*(c*r1**(m-1) - d*r1**(-m-1))
    return mp.sqrt(-dphi/dq)

if __name__ == '__main__':
    print("103 pt_slot.py -- P~ own slot. FLOAT, INDICATIVE (Perron part inherits 102's plug-ins).")
    print("\n[1] kappa_ext(m) (exact 1-D harmonic formulas):")
    for m in (1, 2, 3, 5, 10, 30, 100, 264, 603, 3000, 10**5):
        k = kappa_ext(m); print(f"   m={m:>6}: kappa_ext = {float(k):.6g}   sqrt(1+k^2) = {float(mp.sqrt(1+k*k)):.6g}")
    ks = [float(kappa_ext(m)) for m in range(1, 4001)]
    mono = all(ks[i] >= ks[i+1] for i in range(len(ks)-1))
    print(f"   monotone decreasing in m on [1,4000]: {mono};  limit m->inf = sqrt(coth-ratio) -> 1 (checked at 1e5 above)")
    f_all = math.sqrt(1 + ks[0]**2)
    f_264 = math.sqrt(1 + float(kappa_ext(264))**2)
    print(f"   factor over all m>=1: {f_all:.5g};  over m>=264: {max(math.sqrt(1+x*x) for x in ks[263:]):.5g}")

    _argv = sys.argv; sys.argv = [sys.argv[0]]
    import r101_nk as Q
    sys.argv = _argv
    r = Q.R.run(1.0, 290, 'SP1'); W = Q.rows_w(290); sgt, _ = Q.Sgt_w(r)
    print("\n[2] Perron (5x5 c,t,g,e,l; P~ column = 0 exactly, so P~ is a sink and drops out of the spectrum)")
    print("    columns: case | Perron eps=1e-6/1e-5/1e-4/3e-4 | eps*")
    for CT0 in (W['C_TA'], 300.0):
        for Ex0 in (40.2, 5.29):
            for lab, ft, fg in (('Q_D-equivalent (no ext. term)', 1.0, 1.0),
                                ('Q_N, t-tail m>=264, E-hat all m', f_264, f_all),
                                ('Q_N, worst: both all m', f_all, f_all)):
                CT, Ex = CT0*ft, Ex0*fg
                pr = [Q.perron(Q.base_vals(r, W, e, CT, Ex, sgt), False) for e in (1e-6, 1e-5, 1e-4, 3e-4)]
                es = Q.bis(lambda x: Q.perron(Q.base_vals(r, W, x, CT, Ex, sgt), False) < 1, -12, -1)
                print(f"   C_TA={CT0:.0f} E_x={Ex0} [{lab}] (C_TA {CT:.4g}, E_x {Ex:.4g}): " + " / ".join(f"{p:.4g}" for p in pr)
                      + f" | eps* = {es if es is None else f'{es:.3g}'}")
    # E_x threshold with P~ gone
    v = Q.base_vals(r, W, 1e-5, W['C_TA'], 40.2, sgt)
    thr = Q.bis(lambda x: Q.perron(dict(v, E_x=x), False) < 1, -2, 8)
    print(f"\n   E_x threshold (C_TA 681, eps 1e-5, P~ column 0): {thr if thr is None else f'{thr:.4g}'}")
    v = Q.base_vals(r, W, 1e-4, W['C_TA'], 40.2, sgt)
    thr = Q.bis(lambda x: Q.perron(dict(v, E_x=x), False) < 1, -2, 8)
    print(f"   E_x threshold (C_TA 681, eps 1e-4): {thr if thr is None else f'{thr:.4g}'}")
    # target at the 102 working pair with the Q_N factors
    for CT0, Ex0 in ((W['C_TA'], 40.2), (300.0, 5.29)):
        v = Q.base_vals(r, W, 1e-6, CT0*f_264, Ex0*f_all, sgt)
        o = Q.opt_target(v, False)
        print(f"   target eps=1e-6, C_TA={CT0*f_264:.4g}, E_x={Ex0*f_all:.4g}: Z0 {o['Z0']:.3g} F* {o['F']:.3g} Z2 {o['Z2']:.3g}")
