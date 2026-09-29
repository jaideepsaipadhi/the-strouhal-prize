import sys,time; sys.argv=['x',sys.argv[1],sys.argv[2]]
exec(open('certify_osc.py').read().split('# ---- assembly')[0])
for nm in ['K2','K3','K4','K5','K8','K9','K10','K11']:
    t=time.time(); print(nm,[round(B(nm,j,False,C_),3) for j in (0,1)], round(time.time()-t,1),flush=True)
