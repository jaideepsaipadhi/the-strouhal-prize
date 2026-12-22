"""usage: probe0.py part nparts : m=0 rows of the raw harmonic-0 operator on the odd-class basis (turns T-tested blocks into V-tested ones)"""
import sys;from common import *
PART,NP=map(int,sys.argv[1:3]);R=Reduced(SPEC%1,r_d=8.0,M_in=96,n=40,s=1.2,m0=16);cp,Om=orbit(1);cm=np.zeros_like(cp);cm[1]=cp[1]
C=R.C;V=bases(R)[1];o=offs(V);n=C.n;M=C.M;N=o[-1];dof=np.concatenate([np.full(V[j].shape[1],j) for j in range(n)]);cols=np.arange(N)[PART::NP];t0=time.time()
for ch in range(0,len(cols),400):
    f='%s/m0_p%d_%05d.npz'%(OUT,PART,ch)
    if os.path.exists(f): continue
    cc=cols[ch:ch+400];Y=np.zeros((len(cc),n),complex)
    for a,q in enumerate(cc):
        j=dof[q];dc=np.zeros_like(cm);dc[1][:,j]=V[j][:,q-o[j]];Y[a]=GJ.jac_array(C,cm,Om,dc,real=False)[1][M]
    np.savez(f+'.t.npz',cols=cc,Y=Y);os.replace(f+'.t.npz',f);print(ch,'%.0fs'%(time.time()-t0),flush=True)
print('ALLDONE',flush=True)
