import sys,os,time; sys.argv=['x','1.6','1.7']
src=open('certify_osc.py').read().split('# ---- assembly')[0]
exec(src)
for nm in ['K1','K2','K3','K4','K5','K6','K7','K8','K9','K10','K11']:
    for j in (0,1):
        t=time.time(); v=B(nm,j,False,C_); print(nm,j,round(v,4),f'{time.time()-t:.1f}s',flush=True)
        if time.time()-t>20: break
