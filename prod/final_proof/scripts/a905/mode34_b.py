"""g5 env: interpolate to g5, pack s5 + 1e-3*mode (unit X)"""
import sys;sys.path.insert(0,'../a894')
from common import *
K=10;C0=gc._core_for(SPEC0%1);C=gc._core_for(SPEC%1);d=C.M-C0.M;w=np.sqrt(np.asarray(C.wq))[:,None];rr=np.asarray(C.rq);R=[1.,48.];f=lambda C_:np.concatenate([np.asarray(C_.basis.eval(rr,k))*w for k in range(3)]+[1e3*np.asarray(C_.basis.eval(np.array(R),k)) for k in range(4)])
A,B=f(C),f(C0);s=np.linalg.norm(A,axis=0);s[s==0]=1;I=np.linalg.lstsq(A/s,B,rcond=1e-13)[0]/s[:,None];z=np.load(OUT+'/orbit_s5.npz');c=padK(z['c'],K)
for T in '34':
    q=np.load('/tmp/mode%s_g1.npz'%T);u=np.zeros((21,2*C.M+1,C.n),complex);u[:,d:d+353]=np.einsum('ij,kmj->kmi',I,padK(q['c'],K));np.savez('/tmp/dir_m%s.npz'%T,c=u,om=q['om']);np.savez('/tmp/dir_m%s_orb.npz'%T,x=gc.pack_x(c+1e-3*u,float(z['Om'])+1e-3*float(q['om']),SPEC%K));print(T,'ok')
