#!/usr/bin/env python3
"""84 (r78) -- joint threshold: T-row Lip rows (S_gt, S_gg, S_tt, S_Jt, S_Om_t, S_Om_g, S_gc) scaled by h, collars (C_TA, E_x) by f;
largest f with best target F* >= 1e-12, per h, eps.  SP1, alpha = 1.  FLOAT, INDICATIVE.   Run: python3 scripts/r78_joint.py 290 > scripts/r78_joint_290.log
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r78_param as R, r78_nk as N, r78_thresh as T, r78_main as M
K = int(sys.argv[1]) if len(sys.argv) > 1 else 290
r = R.run(1.0, K, 'SP1')
print(f"84 r78_joint.py K_E={K} SP1 alpha=1: C_TA={r['C_TA']:.4g} E_x={r['E_x']:.4g}; S_gt={r['L']['S_gt']:.3g} S_gg={r['L']['S_gg']:.3g} S_tt={r['L']['S_tt']:.3g}")
SROWS = ('lip_S_gt', 'lip_S_gg', 'lip_S_tt', 'lip_S_Jt', 'lip_S_Om_t', 'lip_S_Om_g', 'lip_S_gc')
for eps in (1e-5, 1e-7):
    for h in (1.0, 0.1, 0.03, 0.01, 1e-3, 0.0):
        def V(f):
            v = N.vals_for(r, dict(N.P4, Ep_X=eps)); v['cP'] = 0.0; v['MPf'] = 1.0
            for k in SROWS: v[k] *= h
            return T.scaled(v, f, f)
        F0 = M.best(V(0.0))['F']
        fF = T.bisect_log(lambda x: M.best(V(x))['F'] >= 1e-12, -6, 0, n=9)
        print(f"  eps={eps:.0e} h={h:g}: F*(collars 0) = {F0:.3g};  F >= 1e-12 needs f <= {fF}  -> C_TA <= {fF and fF*r['C_TA']:.3g}, E_x <= {fF and fF*r['E_x']:.3g}" if fF else
              f"  eps={eps:.0e} h={h:g}: F*(collars 0) = {F0:.3g};  F >= 1e-12 unreachable", flush=True)
