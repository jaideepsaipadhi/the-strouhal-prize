# 182: stream-function partition constant c = sup ||D(chit*chi)|| / ||D chi||  (chi in H^1_0 of the annulus), chit log-smoothstep
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys
from ke_resolvent import ops
import lr_near
RD,hx0,Nth=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3])
n=int(round(np.log(RD)/hx0)); hx=np.log(RD)/n; hth=2*np.pi/Nth; xi=hx*np.arange(n+1); m=n-1; N=m*Nth
O=ops(n,Nth,hx,hth); D=O['D'].tocsr(); G=(D.T@D).tocsc(); lu=sla.splu(G)
X=np.repeat(xi[1:n],Nth); r=np.exp(X)
def sm(a,b): t=np.clip((np.log(r)-np.log(a))/np.log(b/a),0,1); return 3*t*t-2*t**3
for name,(a,b) in [('chit1 [28.9,34.7]',(28.9,34.7)),('chit2 = 1-chit1',(28.9,34.7)),('wider [26,38]',(26,38)),('[24,42]',(24,42))]:
    c=1-sm(a,b) if 'chit2' not in name else sm(a,b)
    mv=lambda q: D@(c*lu.solve(D.T@q)); rmv=lambda v: D@lu.solve(c*(D.T@v))
    print(name, lr_near.lanczos(lambda q: mv(q.real).astype(complex), lambda v: rmv(v.real).astype(complex), D.shape[0]))
