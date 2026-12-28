import numpy as np,sys
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from flow9 import Spl,fwd
np.set_printoptions(precision=2,linewidth=250)
q=np.load(sys.argv[1]);C=q['c'][:3];rk=q['rk'];SB=np.array([4.79,3.13,3.11]);S=Spl(C.astype(float),rk,52,11,[0]);xi=np.array([.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.97]);kn=np.log(rk)
R0=float(sys.argv[2]);j0=int(np.searchsorted(rk,R0));rho=np.linspace(kn[j0],kn[j0+6],25);th=fwd(rho,np.tile(xi,(len(rho),1)))[0];o=S.polar(rho,th,val=True)
for i in range(int(sys.argv[3]) if len(sys.argv)>3 else 1):
    print('solution',i,'theta',th[0]);print('psi');print(o[5][i,0][::2]);print('r^2 omega');print((o[2]+o[4])[i,0][::4])
