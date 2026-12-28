import numpy as np,sys
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from flow9 import Spl,fwd
np.set_printoptions(precision=2,linewidth=250)
q=np.load('/tmp/w915/dumpA.npz');T=q['T0'];U=q['U0'][:,:,:,:9];rk=np.load('/tmp/w915/rk9Y.npy');kn=np.log(rk)
f=lambda A:Spl(A.transpose(3,0,1,2).astype(float),rk,52,11,[0]);ST,SU=f(T[...,:6]),f(U);nxi=52
RCF,RCE=6e9,6e10;Rf=np.exp(np.linspace(np.log(RCF),np.log(RCE),24));xf=(np.arange(4*nxi)+.5)/(4*nxi);tf,tx=fwd(np.log(Rf),np.tile(xf,(24,1)))[:2];om=lambda S:S.polar(np.log(Rf),tf,lap=True)[0][:,0];W=np.sqrt(tx/(4*nxi))*Rf[:,None]**-.25*(Rf[:,None]/RCF)**.5
A0=(om(SU)*W).reshape(9,-1).T;b0=-(om(ST)*W).reshape(6,-1).T;us=np.linalg.norm(A0,axis=0);od=np.array([0,1,1,2,2,3,3,4,4]);SG=1e-3
for i in (0,1):
    Am=np.linalg.norm(b0[:,i]);a_=Am*.1**od;cs=a_/us;p=np.linalg.lstsq(np.r_[A0/(SG*Am),np.diag(us/a_)]*cs,np.r_[b0[:,i]/(SG*Am),0*a_],rcond=1e-15)[0]*cs;print('solution',i,'p us/a',p*us/a_)
    for R0 in (1e6,1e8,1e9,6e9,1e10,4e10,1e11):
        j0=int(np.searchsorted(rk,R0));xi=np.array([.05,.2,.3,.4,.5,.6,.7,.8,.9,.97]);rho=np.linspace(kn[j0],kn[j0+2],9);th=fwd(rho,np.tile(xi,(len(rho),1)))[0];o=ST.polar(rho,th,val=True)[:,i,0];u=SU.polar(rho,th,val=True)[:,:,0];z=o+np.tensordot(p,u.transpose(1,0,2,3),1)
        print(' r=%.1e theta'%R0,th[0]);print('   psi of T0',o[5][0],'\n   psi left ',z[5][0],'\n             ',z[5][2],'\n             ',z[5][4],'\n             ',z[5][8],'\n   r2om left',(z[2]+z[4])[0],'\n             ',(z[2]+z[4])[2],'\n             ',(z[2]+z[4])[4])
