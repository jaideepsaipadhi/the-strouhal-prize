"""96 (band split) cost model.  Uses certinv2.model (56/74 flop+RAM model, v2 split on, 0.13 TF pod rate).
  per-harmonic block : n_k = Sigma p * s_k with Sigma p = 1504 radial nodes (80 sec 3.4), s_k = real DOF per radial node.
                       n_k = 1.82e6 (task statement)  =>  s_k = 1210.
  coupled core k < K_low : dense in k: n = K_low n_k, s = K_low s_k (one radial chain, all harmonics per node).
  band K_low <= k < K_E : one certinv2 per harmonic (n_k, s_k), plus the coupling norms ||B_kq||_w (sparse, O(nnz)).
  rad_mode=both doubles when Lrad != 0 (74 sec 1.2): factor RADF.
usage: python3 kb_cost.py"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import certinv2 as C2
NP, NK = 1504, 1.82e6; SK = NK/NP; RADF = 2.0; CAP = 55.0
def best(n, s, N, cap=CAP):
    b = None
    for E in range(2, max(3, N//3) + 1):
        r = C2.model(n, s, E, rho=0.34)
        if r and (b is None or r['hours'] < b['hours']) and r['ram_GB'] <= cap: b = r
    if b is None:   # nothing fits: report the min-RAM point
        rs = [C2.model(n, s, E, rho=0.34) for E in range(2, max(3, N//3) + 1)]
        rs = [r for r in rs if r]; b = min(rs, key=lambda r: r['ram_GB']); b['over_cap'] = True
    return b
h = best(NK, SK, NP)
print("per-harmonic certinv2 (n=%.3g, s=%.0f): E=%d  %.1f h (x%.0f rad_mode both = %.1f h)  RAM %.1f GB%s  disk %.0f GB" % (
    NK, SK, h['E'], h['hours'], RADF, RADF*h['hours'], h['ram_GB'], ' OVER CAP' if h.get('over_cap') else '', h['disk_GB']))
print("  shares:", {k: round(v, 3) for k, v in h['share'].items()})
core = {}
print("\ncoupled core k<K_low (dense in k; all harmonics on one radial chain):")
for KL in (1, 2, 3, 4, 6, 8, 12, 16, 25):
    c = best(KL*NK, KL*SK, NP); core[KL] = c
    print("  K_low=%3d  n=%.3g  E=%d  %.3g pod-h (x2 = %.3g)  RAM %.0f GB%s" % (KL, KL*NK, c['E'], c['hours'], RADF*c['hours'],
          c['ram_GB'], '  OVER CAP (min-RAM point)' if c.get('over_cap') else ''))
print("\ntotal = core(K_low) + (K_E - K_low) * per-harmonic   [pod-h, rad_mode both]")
for KE in (130, 200, 290):
    for KL in (1, 2, 4, 8, 12, 16, 25):
        if KL >= KE: continue
        tot = RADF*(core[KL]['hours'] + (KE-KL)*h['hours'])
        print("  K_E=%3d K_low=%3d : core %.3g + band %.3g = %.3g pod-h%s" % (KE, KL, RADF*core[KL]['hours'],
              RADF*(KE-KL)*h['hours'], tot, '  [core over RAM cap]' if core[KL].get('over_cap') else ''))
json.dump(dict(per_harm=h, core={k: v for k, v in core.items()}), open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
          'kb_cost.json'), 'w'), indent=1, default=float)
