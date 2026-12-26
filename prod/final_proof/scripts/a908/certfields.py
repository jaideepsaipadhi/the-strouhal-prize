"""908: (exec'd) grid and fields of the corrected global certificates on the whole exterior.  Defines G (spline space from the cylinder), U (base flow, harmonics 0..KB), cert(i) -> (u_r,u_t,om)[k=0..KX] at the nodes,
 dOm_i, beta.   needs: KT (test harmonics), RM, HS, HMAX, NXI in the environment ; CORR = file of gsolve.py"""
import sys,os;sys.path.insert(0,'../a894');sys.path.insert(0,'.');os.environ['PD']='5';os.environ['NQ']='6'
from common import *
import osg2
from osg2 import *
from outres2 import lowmats
from gmode import Modes
from scipy.linalg import cholesky_banded,cho_solve_banded
_src=open('certres4.py').read();exec(_src[_src.index("CT=np.complex128"):_src.index("fac=[];BO={}")]);exec(_src[_src.index("CO=[np.load"):_src.index("g=lambda f,k:")])
def cert(i):
    if os.environ.get('NOBASE'): return corr_nodes(i)+np.zeros((3,KX+1,nq,ns),CT)                       # certificates that consist of spline fields only
    z=np.load(files[i]);c=z['c'];Kc=(c.shape[0]-1)//2;kx=min(KX,Kc);f=spec(C1.basis,c[Kc:Kc+kx+1].astype(complex),m1,R[:ni]);x=glue(tonodes(f,m1,abs(m1)<=140,KX),outer_nodes(CL['rk'],int(CL['nxi']),PC,nc,getc(i),KX,False))[0]
    if CO is not None: x+=corr_nodes(i)
    return x
dOm=np.array(dO)+COw
