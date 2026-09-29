import sys,os,faulthandler; faulthandler.enable(); sys.argv=['x','0.95','1.0']
src=open('certify_osc.py').read().split('# ---- assembly')[0]
exec(src)
for nm in ['K8','K12x','K2','K9','K3','K4']:
    if nm=='K12x': continue
    for E in (False,True):
        print(nm,E,'B1',B(nm,1,E,C_),flush=True)
