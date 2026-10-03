import json, glob, re
rows = []
for f in sorted(glob.glob('f325_*.json')):
    d = json.load(open(f)); tag = f[5:-5]
    c = d['continuation']; gi = c[-1][2] if c else float('nan')
    top = max(((k, w) for k, w in d['null_blocks'].items()), key=lambda t: t[1])
    rows.append((tag, d['NC'], d['NETA'], d['A1_reached'], d['reached'], d['smin'], gi, top))
print(f"{'tag':22s} n  neta  A1*/A1@stop  reached  smin(J)   ||J^-1||@last  top null block")
for r in rows: print(f"{r[0]:22s} {r[1]:3d} {r[2]:3d}  {r[3]:.4f}   {str(r[4]):5s}  {r[5]:.2e}  {r[6]:.4g}   {r[7][0]}:{r[7][1]:.2f}")
