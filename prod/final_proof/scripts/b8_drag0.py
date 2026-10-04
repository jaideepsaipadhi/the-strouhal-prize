"""b8_drag0.py -- 90 Sec.3b: rigorous s_D (Theorem B-rad) on the Galerkin k = 0 time-mean block with the drag border.
  python3 b8_drag0.py SEED.npz [E,p,M]     (seed from b8_seed.py; runs: base flow Re 65, seed @ its Re, seed field @ Re 65)"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certinv2 as C
seed = sys.argv[1] if len(sys.argv) > 1 else None
size = tuple(int(v) for v in (sys.argv[2] if len(sys.argv) > 2 else '4,8,6').split(','))
runs = [('base flow', None, True)] + ([('seed @ own Re', seed, True), ('seed field @ Re 65', seed, False)] if seed else [])
for name, sd, own in runs:
    r = C.drag_k0_galerkin(sd, size, 65.0, rad=True, seed_Re=own)
    keep = ('n', 'Re', 'bound', 'bound_L', 'sD_re', 'sD_im', 'sD_float', 'sD_abs_low', 'excl0', 'sinv_abs_up', 'max_dW', 'max_W',
            'max_dLam', 'max_Lam', 'enclose_modes', 'elim_check', 'smin_L0', 'smin2_L0', 'smin_L0D', 'realify_consistent', 't')
    print(json.dumps(dict(run=name, size=size, **{k: r[k] for k in keep}), default=float), flush=True)
