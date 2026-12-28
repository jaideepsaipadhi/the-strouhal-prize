import numpy as np,sys
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from flow9 import Spl,fwd
np.set_printoptions(precision=2,linewidth=250)
q=np.load('/tmp/w915/dumpA.npz');T=q['T0'];U=q['U0'][:,:,:,:9];rk=np.load('/tmp/w915/rk9Y.npy');kn=np.log(rk)
f=lambda A:Spl(A.transpose(3,0,1,2).astype(float),rk,52,11,[0]);sel=[0,1,5,34];ST,SU=f(T[...,sel]),f(U);nxi=52;od=np.array([0,1,1,2,2,3,3,4,4])
def ev(S,R): xf=(np.arange(4*nxi)+.5)/(4*nxi);tf,tx=fwd(np.log(R),np.tile(xf,(len(R),1)))[:2];o=S.polar(np.log(R),tf,val=True)[:,:,0];return o[5],o[2]+o[4],tx
def fit(RCF,RCE,SW,SP,PR):
    Rf=np.exp(np.linspace(np.log(RCF),np.log(RCE),24));pU,wU,tx=ev(SU,Rf);pT,wT,_=ev(ST,Rf);W=np.sqrt(tx/(4*nxi))*Rf[:,None]**-.25*(Rf[:,None]/RCF)**.5;V=np.sqrt(1/(24*4*nxi))*np.ones((24,4*nxi))
    Aw=(wU*W).reshape(9,-1).T;bw=-(wT*W).reshape(len(sel),-1).T;Ap=(pU*V).reshape(9,-1).T;bp=-(pT*V).reshape(len(sel),-1).T;us=abs(pU[:,0]).max(1);P=[]
    for i in range(len(sel)): Mw,Mp=np.linalg.norm(bw[:,i]),np.linalg.norm(bp[:,i]);a_=Mp*PR**od;cs=a_/us;p=np.linalg.lstsq(np.r_[Aw/(SW*Mw),Ap/(SP*Mp),np.diag(us/a_)]*cs,np.r_[bw[:,i]/(SW*Mw),bp[:,i]/(SP*Mp),0*a_],rcond=1e-15)[0]*cs;P.append((p,p*us/a_,np.linalg.norm(Aw@p-bw[:,i])/Mw,np.linalg.norm(Ap@p-bp[:,i])/Mp))
    return P
Rs=np.array([1e6,1e7,1e8,3e8,1e9,2e9,3e9,4e9,6e9,1e10,2e10,4e10,8e10,1.5e11]);pU,wU,tx=ev(SU,Rs);pT,wT,_=ev(ST,Rs);N=lambda w:np.sqrt((w**2*tx).mean(-1))
for a in ((6e9,6e10,1e-3,1e-1,.1),(6e9,6e10,1e-3,1e-2,.1),(6e9,6e10,1e-2,1e-2,.1),(6e9,2e10,1e-3,1e-2,.1),(6e9,6e10,1e-3,1e-2,.01),(6e9,6e10,1e-4,1e-2,.03)):
    print('fit %s'%(a,))
    for s,i in enumerate(sel):
        p,ps,mw,mp=fit(*a)[s];zp=pT[s]+np.tensordot(p,pU,1);zw=wT[s]+np.tensordot(p,wU,1);print('  sol %2d p/prior %s misfit om %.1e psi %.1e | psi left %s | om left (rel) %s'%(i,ps,mw,mp,' '.join('%.0e:%.1e'%(r,v) for r,v in zip(Rs[4:],abs(zp).max(1)[4:])),' '.join('%.0e:%.1e'%(r,v) for r,v in zip(Rs[4:],(N(zw)/N(wT[s]))[4:]))))
