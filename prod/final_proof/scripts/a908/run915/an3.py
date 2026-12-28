import numpy as np,sys
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from flow9 import Spl,fwd
np.set_printoptions(precision=3,linewidth=230)
q=np.load(sys.argv[1]);T=q['T0'];U=q['U0'][:,:,:,:9];rk=np.load('/tmp/w915/rk9Y.npy');SB=q['SB'];nx=T.shape[1]
f=lambda A:Spl(A.transpose(3,0,1,2).astype(float),rk[:],52,11,[0])
ST,SU=f(T),f(U);xi=(np.arange(208)+.5)/208
def om(S,R):
    rho=np.log(R);th=fwd(rho,np.tile(xi,(len(R),1)))[0];tx=fwd(rho,np.tile(xi,(len(R),1)))[1];return S.polar(rho,th,lap=True)[0][:,0],th,tx          # r^2 omega
Rs=np.array([1e4,1e5,1e6,1e7,1e8,3e8,1e9,2e9,3e9,4e9,6e9,1e10,2e10,4e10,8e10,1.5e11]);wT,th,tx=om(ST,Rs);wU,_,_=om(SU,Rs);E=lambda w:np.sqrt((w**2*tx/208).sum(-1))/Rs            # (int omega^2 r dtheta)^(1/2) r^(1/2)
for i in (0,1,5,34): print('solution %d: |omega| (L2 on circles x r^{..}) '%i,' '.join('%.0e:%.2e'%(r,v) for r,v in zip(Rs,E(wT[i])*Rs**.75)))
for j in range(9): print('unit %d'%j,' '.join('%.0e:%.2e'%(r,v) for r,v in zip(Rs,E(wU[j])*Rs**.75)))
CR=3e9;od=np.array([0,1,1,2,2,3,3,4,4])
for r0,r1 in ((4e9,2e10),(6e9,6e10)):
    R=np.exp(np.linspace(np.log(r0),np.log(r1),24));aT,th_,tx_=om(ST,R);aU,_,_=om(SU,R);W=np.sqrt(tx_/208)/R[:,None]*(R[:,None]**.75)*(R[:,None]/r0)**.5
    for SG in (1e-1,1e-2,1e-3,1e-4,1e-5):
        for i in (0,1,5,34):
            b=-(aT[i]*W).ravel();A=(aU*W).reshape(9,-1).T;us=np.sqrt((A**2).sum(0));Am=np.linalg.norm(b);a_=Am*.1**od;cs=a_/us;p=np.linalg.lstsq(np.r_[A/(SG*Am),np.diag(us/a_)]*cs,np.r_[b/(SG*Am),0*a_],rcond=1e-15)[0]*cs;D=E(wT[i]+np.tensordot(p,wU,1))/E(wT[i])
            print('fit %.0e-%.0e SG %.0e sol %2d: p.us/a_ %s misfit %.1e ; left (vorticity, relative) %s'%(r0,r1,SG,i,p*us/a_,np.linalg.norm(A@p-b)/Am,' '.join('%.0e:%.1e'%(r,v) for r,v in zip(Rs[4:],D[4:]))))
