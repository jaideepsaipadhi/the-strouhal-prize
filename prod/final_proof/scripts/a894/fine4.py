"""stage 2 of fine3: coarse Newton response A r to the restricted remainder; l1 sizes per harmonic"""
from space import *
q=np.load(OUT+'/two_stage.npz');K=int(q['K']);z=np.load(OUT+'/orbit_r5b.npz');gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,padK(z['c'],K),float(z['Om']),refine=1);S=X.S;G=X.G1+S.gram('W');X.G=G
def op(u): y,p=X.J(u[0],u[1]);return X.Pinv(y),p
tw=np.array([1.]+[2.]*K);tot=None
for nm in ('wall','trace','last','mid'):
    b=(X.Pinv(q['r_'+nm]),float(q['ph_'+nm]));x,_,_,h=gmres(op,X.ip,X.Gap,b,3e-3,40,lambda *a:None);g=X.Gap(x)[0];kc=np.array([np.sqrt((x[0][S.sl(k)].conj()@g[S.sl(k)]).real/(2 if k else 1)) for k in range(K+1)]);np.savez(OUT+'/ts_%s.npz'%nm,z=x[0],om=x[1])
    print('%-6s l1: fine %.2e coarse %.2e | coarse per k'%(nm,(q['kf_'+nm]*tw).sum(),(kc*tw).sum()),' '.join('%.0e'%v for v in kc[:6]),'dOm %.1e its %d'%(x[1],len(h)),flush=True)
print('ALLDONE')
