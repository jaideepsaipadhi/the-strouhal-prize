"""908: total traces of the g6 orbit on r=48 (psi, psi_r, om, om_r; k=0..16), background r sin(th) removed.  env g6"""
import sys;sys.path.insert(0,'../a894')
from common import *
import gal_bc as gb
K=16;zz=np.load(__import__('os').environ.get('ORB',OUT+'/orbit_K16.npz'));cb=padK(zz['c'],K);Om=float(zz['Om']);C=gc._core_for(SPEC%K);b=C.basis;M=C.M;R=float(__import__('os').environ.get('RTR',b.nodes[-1]));T=gb.trace_coeffs(b,cb,R)+gb._lift_trace(K,M)*(R==float(b.nodes[-1]))
T=np.array([T[K+k].T for k in range(K+1)]);T[0]+=gb._base_trace(R,M);T0=T.copy()
s=np.zeros(2*M+1,complex);s[M+1],s[M-1]=1/2j,-1/2j;T[0,0]-=R*s;T[0,1]-=s
o=[gb.omega_from_psi(T[k],R,M) for k in range(K+1)];D=float(np.real(gb.drag_functional(b,cb,.04)[0][K]));np.savez(sys.argv[1] if len(sys.argv)>1 else '/tmp/w908/trace_g6.npz',D=D,T=T,om=np.array([a[0] for a in o]),omr=np.array([a[1] for a in o]),Om=Om,M=M,R=R)
m=np.arange(-M,M+1)
for k in range(8): print('k %d: rms psi %.2e  psi_r %.2e  om %.2e  om_r %.2e  | parity defect %.1e | tail |m|>200 of om %.1e'%(k,*[np.linalg.norm(a) for a in (T[k,0],T[k,1],o[k][0],o[k][1])],abs(T[k,0]-(-1)**(k+1)*T[k,0][::-1]).max(),abs(o[k][0][abs(m)>200]).max()))
print('drag',D)
