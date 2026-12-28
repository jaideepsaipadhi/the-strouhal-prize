import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
import form
np.set_printoptions(precision=2,linewidth=200)
rk,thg,A=setup(3,1050,9.5e8);A.fun=None
import cell3 as M_
_o=M_.cform;_b=A.best2;_f=M_.form_val
def b2(C,price,H,cap,sm,h1,h2,rb,tp):
    o=_b(C,price,H,cap,sm,h1,h2,rb,tp);P=C+np.diag(price(*o).ravel());e=np.linalg.eigvalsh(P/np.sqrt(np.abs(np.einsum('nii,njj->nij',P,P))))[:,0];print('best2',o,'smallest scaled eigenvalues at the 25 points',e);c=P[12];d=1/np.sqrt(abs(np.diag(c)));print('diag',np.diag(c));print(c*d[:,None]*d);return o
A.best2=b2;j=int(np.argmin(abs(np.log(rk/float(sys.argv[1])))));q=int(sys.argv[2]);th=thg[j][q:q+2];A.reset()
try: A.strip(rk[j],rk[j+1],th)
except Exception as e: print('E',e)
_fi=A.finish
def fi(done,Dp,h1,h2,Tf,T1,T2,Tp,fp=None):
    print('Tf',Tf,'Dp',Dp,'T',T1,T2,Tp);[print('Z max',abs(q[0]).max(),'nan',np.isnan(q[0]).sum(),'Q0',abs(q[1]).max(),np.isnan(q[1]).sum()) for q in done];return _fi(done,Dp,h1,h2,Tf,T1,T2,Tp,fp)
A.finish=fi;A.reset()
try: A.strip(rk[j],rk[j+1],th)
except Exception as e: print('E',e)
print('eQ',A.eQ,'price',A.price)
A.finish=_fi;A.reset()
try: A.strip(rk[j],rk[j+1],th)
except Exception as e:
    import traceback;tb=e.__traceback__
    while tb.tb_next and tb.tb_frame.f_code.co_name!='finish': tb=tb.tb_next
    L=tb.tb_frame.f_locals;print(tb.tb_frame.f_code.co_name)
    for k in ('Gm','Lc','Yy','Yf','Gf','Sg','Mf','F','Gx','d'):
        v=L.get(k)
        if v is not None: print(k,np.shape(v),'nan',np.isnan(v).sum(),'inf',np.isinf(v).sum(),'max %.2e'%np.nanmax(np.abs(v)),'min |diag| %.2e'%np.abs(np.diag(v)).min() if np.ndim(v)==2 and v.shape[0]==v.shape[1] else '')
