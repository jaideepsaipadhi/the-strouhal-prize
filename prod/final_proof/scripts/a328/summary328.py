import json, glob, re
rows = []
for f in sorted(glob.glob('f328_*.json')):
    d = json.load(open(f)); t = f[5:-5]; a = d.get('at_A1_02228') or {}
    rows.append((t, d['KC'], d['NC'], d['NETA'], d['TNORM'], d['CLOSE'], d.get('A1_fold'), d['A1_reached'], a.get('Jinv')))
print(f"{'tag':28s} K  n  ne TNORM     CLOSE  A1*(fold)   A1 reached  ||J^-1||@0.2228")
for r in rows:
    print(f"{r[0]:28s} {r[1]} {r[2]:3d} {r[3]:2d} {r[4]:9s} {r[5]:5s}  {('%.4f' % r[6]) if r[6] else 'none':9s}  {r[7]:.4f}     {('%.4g' % r[8]) if r[8] else '-'}")
