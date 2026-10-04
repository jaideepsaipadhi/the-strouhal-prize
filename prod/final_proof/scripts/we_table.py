# we_table: tabulate rho_R (wake-edge mismatch) from we_sweep_*.log; power-law fits in R2.  IND.
import json, numpy as np, sys
for f in ('fx', 'fy'):
    try: L = [json.loads(l) for l in open('we_sweep_%s.log' % f) if l.startswith('{')]
    except FileNotFoundError: continue
    L = [d for d in L if 'rho_%s_S1_scaled' % f in d]
    ks = sorted(set(d['k'] for d in L)); Rs = sorted(set(d['R2'] for d in L))
    for key in ('S1_scaled', 'S1_37_50', 'edge', 'far'):
        print('\n[%s] %s  (rows k, cols R2=%s)' % (f, key, Rs))
        for k in ks:
            row = {d['R2']: d.get(('rho_%s_%s' if key.startswith('S1') else '%s_%s') % ((f, key) if key.startswith('S1') else (key, f))) for d in L if d['k'] == k}
            vals = [row.get(R) for R in Rs]
            fit = ''
            pts = [(R, v) for R, v in zip(Rs, vals) if v]
            if len(pts) >= 2:
                p = np.polyfit(np.log([a for a, _ in pts]), np.log([b for _, b in pts]), 1)[0]; fit = '  slope %.2f' % p
            print('k=%-3d ' % k + '  '.join('%9.2e' % v if v is not None else '    -    ' for v in vals) + fit)
