import os,subprocess,math
for PQ,PHI in [(1.01,.012),(1.02,.022),(1.03,.032)]:
    code=f"""
import os; os.environ['PQ']='{PQ}'; os.environ['PHI']='{PHI}'
import sys; sys.argv=['x']
src=open('/root/cyl/lever2.py').read().replace("for x0 in [1e10,1e12,1e13,1e14]:","for x0 in []:")
exec(src)
import numpy as np
res=[]
for x0 in [1e10,1e11,1e12,1e13,1e14]:
    tot,_=Nlin(x0)
    F=Fres; resid,_=Nlin(x0); F=Flin
    res.append((x0,tot,resid))
print({PQ},{PHI},' '.join(f'x0={{a:.0e}}:Nlin={{b:.3g}},NUa={{c:.3g}}' for a,b,c in res))
"""
    print(subprocess.run(['python3','-c',code],capture_output=True,text=True,cwd='/root/cyl').stdout.strip())
