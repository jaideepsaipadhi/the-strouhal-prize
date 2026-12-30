"""915: end of the block Gauss-Seidel iteration.  dF1 -> dA1 = T dF1 -> dF2 = G dF1 , the same linear maps for all 35 solutions.  G is fitted on the span of the 35 fields dF1 (least squares in the L^2 norm of the velocity): dF2_i = sum_j g_ij dF1_j + r_i ,
 and the series is summed there: P = (1 - g)^(-1) , dA = P dA1 , dF = P dF2 .  What is left in the equations of the harmonics 0-2 is the coupling of P r ."""
import numpy as np
W='/tmp/w915/';L=lambda f:dict(np.load(W+f+'.npz'));F1,F2=L('dF'),L('dF2');assert np.array_equal(F1['rk'],F2['rk']);rk=F1['rk'];h=np.gradient(np.log(rk))
def feat(c):
    n,NR,NX,NC=c.shape;lk=np.log(rk);tg=np.array([lk[max(0,min(len(rk)-1,i-5))] for i in range(NR+1)]);dr=np.maximum(np.diff(np.r_[tg]),1e-3)[:NR-1];hw=np.interp(np.arange(NR),np.arange(len(rk))+5.,h);a=np.diff(c,axis=1)/dr[None,:,None,None]*np.sqrt(hw[:-1])[None,:,None,None];b=np.diff(c,axis=2)*NX*np.sqrt(hw)[None,:,None,None]/3;return np.concatenate([a.reshape(n,-1),b.reshape(n,-1)],1)
be=np.sqrt(np.load('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/beta916.npz')['beta'][:35])
f1,f2=[feat(F['c'][:35].astype(float)*be[:,None,None,None]) for F in (F1,F2)];n1,n2=np.linalg.norm(f1,axis=1),np.linalg.norm(f2,axis=1);print('ratio of the norms',(n2/n1).round(2));rho=(f1*f2).sum(1)/n1**2;print('best scalar',rho.round(2));print('left with a scalar  ',(np.linalg.norm(f2-rho[:,None]*f1,axis=1)/n2).round(2))
G=f1@f1.T;s,V=np.linalg.eigh(G);print('singular values of the span',np.sqrt(np.maximum(s[::-1],0))[:12]);
for cut in (1e-1,3e-2,1e-2,3e-3,1e-3):
    q=np.sqrt(np.maximum(s,0))>cut*np.sqrt(s[-1]);g=(f2@f1.T)@(V[:,q]/s[q])@V[:,q].T;r=f2-g@f1;P=np.linalg.inv(np.eye(35)-g);print('cut %.0e: %d directions , left: %.3f of |dF2| (all together) ; |P r| / |dF2| = %.3f ; |P| = %.2f ; spectral radius of g %.2f'%(cut,q.sum(),np.linalg.norm(r)/np.linalg.norm(f2),np.linalg.norm(P@r)/np.linalg.norm(f2),np.linalg.norm(P,2),abs(np.linalg.eigvals(g)).max()))
np.savez(W+'extrap_feat.npz',f1=f1,f2=f2)
import sys
if len(sys.argv)>1:
    cut=float(sys.argv[1]);q=np.sqrt(np.maximum(s,0))>cut*np.sqrt(s[-1]);g=(f2@f1.T)@(V[:,q]/s[q])@V[:,q].T;P=np.linalg.inv(np.eye(35)-g);P=P*be[None,:]/be[:,None];np.savez(W+'extrapP.npz',P=P)
    mix=lambda a:np.tensordot(P,a[:35].astype(a.dtype if a.dtype.kind=='c' else float),1)
    A,dA,Z,dZ,F=L('yA0'),L('dA1_12'),L('yZ3c'),L('dZc'),L('xF4')
    for k in ('c','w','tc'): A[k]=A[k][:35]+mix(dA[k]);F[k]=F[k][:35]+mix(F2[k])
    A['par']=A['par'][:35];F['par']=F['par'][:35];Z['c']=Z['c'][:35]+mix(dZ['c']);print('max corrections: A %.1e F %.1e Z %.1e w %.1e'%tuple(abs(mix(v)).max() for v in (dA['c'],F2['c'],dZ['c'],dA['w'])))
    np.savez(W+'zA.npz',**A);np.savez(W+'zF.npz',**F);np.savez(W+'zZ.npz',**Z)
