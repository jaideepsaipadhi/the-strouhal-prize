# wk0_rho.py -- assemble 2x2 block majorants (sup over sample points) and spectral radius. FLOAT/IND.
import json,glob,numpy as np
for f in sorted(glob.glob('wk0_run_R*_g*.json')):
    d=json.load(open(f)); B=np.array([[max(r[f'K{i}{m}'] for r in d) for m in (1,2)] for i in (1,2)])
    A=[max(r['A1'] for r in d),max(r['A2'] for r in d)]
    rho=max(abs(np.linalg.eigvals(B))); pw=max(max(r[f'K{i}1']+r[f'K{i}2'] for i in (1,2)) for r in d)
    # pointwise-coupled bound: best constant rescale lambda of u2 weight
    lam=np.geomspace(1e-3,1e3,2001); nl=min(max(max(r['K11']+r['K12']/l,l*r['K21']+r['K22']) for r in d) for l in lam)
    print(f"{f:28s} A1<={A[0]:.1f} A2<={A[1]:.1f}  sup-blocks [[{B[0,0]:.2f},{B[0,1]:.2f}],[{B[1,0]:.2f},{B[1,1]:.2f}]] rho={rho:.2f}  best-lambda norm={nl:.2f}")
