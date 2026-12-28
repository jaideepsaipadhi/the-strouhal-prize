import numpy as np,sys
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from flow9 import Spl,fwd
np.set_printoptions(precision=2,linewidth=250)
q=np.load(sys.argv[1]);C=q['c'][:,:,:,:1].astype(float);rk=q['rk'];SB=np.sqrt(np.load('/tmp/w909/cl_h.npz')['beta'][:35]);kn=np.log(rk);Rl=np.exp(np.array([np.r_[[kn[0]]*11,kn,[kn[-1]]*11][i+1:i+12].mean() for i in range(C.shape[1])]))
for lo in (1e9,1e10,3e10,1e11):
    m=(Rl>=lo)&(Rl<lo*3.16);v=abs(C[:,m]).max((1,3))*SB[:,None];i,x=np.unravel_index(v.argmax(),v.shape);print('%.0e: largest coefficient %.2e solution %d xi-index %d ; by solution (max) %s'%(lo,v.max(),i,x,np.sort(v.max(1))[::-1][:6]))
i=int(sys.argv[2]);S=Spl(C[i:i+1],rk,52,11,[0]);xi=np.array([.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.97,.995])
for R0 in (1e8,1e9,1e10,1e11):
    j0=int(np.searchsorted(rk,R0));rho=np.linspace(kn[j0],kn[j0+3],7);th=fwd(rho,np.tile(xi,(len(rho),1)))[0];o=S.polar(rho,th,val=True);print('solution',i,'r=%.1e'%R0,'theta',th[0]);print('  psi*sqrt(beta)');print(o[5][0,0][::2]*SB[i]);print('  r^2 omega sqrt(beta)');print((o[2]+o[4])[0,0][::3]*SB[i])
