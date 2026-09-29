import sys,os; sys.argv=['x','0.95','1.0']
src=open('certify_osc.py').read().split('# ---- assembly')[0]
exec(src)
import time
for nm in ['K1','K2','K3','K4','K5','K6','K7','K8','K9','K10','K11']:
    t=time.time(); print(nm, B(nm,0,False,C_), f'{time.time()-t:.1f}s', flush=True)
