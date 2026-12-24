"""stage a (g1 env, 1 thread): slow mode U (reduced coords, K=13) -> coefficient array /tmp/modeU_g1.npz.  stage b (g5 env): interpolate to g5, write packed orbit_s1 + eps U"""
import sys
if sys.argv[1]=='a':
    from space import *
    S=Space(13);MF_,KEY,OUTF,REF=(('/tmp/b894/mode_K13.npz','U','/tmp/modeU_g1.npz',5168) if len(sys.argv)<3 else ('/tmp/b894/mode2_K13.npz','A','/tmp/modeV_g1.npz',971));U=np.load(MF_)[KEY];c=S.coef(U[:-1]);n=np.sqrt(S.norm(S.gram()+S.gram('W'),U[:-1])**2+U[-1].real**2);print('norm check %.1f (%g)'%(n,REF));np.savez(OUTF,c=c,om=U[-1].real)
else:
    from common import *
    eps=float(sys.argv[2]);T=sys.argv[4] if len(sys.argv)>4 else 'U';q=np.load('/tmp/mode%s_g1.npz'%T);C0=gc._core_for(SPEC0%1);C=gc._core_for(SPEC%1);d=C.M-C0.M;w=np.sqrt(np.asarray(C.wq))[:,None];rr=np.asarray(C.rq);R=[1.,48.]
    f=lambda C_:np.concatenate([np.asarray(C_.basis.eval(rr,k))*w for k in range(3)]+[1e3*np.asarray(C_.basis.eval(np.array(R),k)) for k in range(4)])
    A,B=f(C),f(C0);s=np.linalg.norm(A,axis=0);s[s==0]=1;I=np.linalg.lstsq(A/s,B,rcond=1e-13)[0]/s[:,None];K=10;u=np.zeros((21,2*C.M+1,C.n),complex);u[:,d:d+353]=np.einsum('ij,kmj->kmi',I,padK(q['c'],K));print('interp err %.1e'%(np.linalg.norm(A@I-B)/np.linalg.norm(B)))
    z=np.load(OUT+'/orbit_s1.npz');c=padK(z['c'],K)+eps*u;Om=float(z['Om'])+eps*float(q['om']);np.savez(sys.argv[3],x=gc.pack_x(c,Om,SPEC%K));np.savez('/tmp/mode%s_g5.npz'%T,c=u,om=q['om'],eps=eps);print('Om',Om)
