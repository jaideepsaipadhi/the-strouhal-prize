"""916, par. 5: S = 2 sum_i beta_i sum_cells q_i^2 r^2 |cell| from the outputs of mode8.py for all stages, with the weights beta916.   usage: sumS.py DIR   (DIR/mode8_{1a,1b,2a,2b,3a,4a,5a}.npz , computed with the weights stored in S5.npz)"""
import sys,os,numpy as np
D=sys.argv[1];H=os.path.dirname(os.path.abspath(__file__));q=np.load(H+'/beta916.npz')['beta'][:35]/np.load(H+'/run916/S5.npz')['beta'][:35];tot=0;use=[]
for t in ('1a','1b','2a','2b','3a','4a','5a'):
    z=np.load(D+'/mode8_%s.npz'%t);S=(z['S']*q).sum(1);rk=z['rk'];j=np.where(S>0)[0];tot+=S.sum();use.append((rk[j[0]],rk[j[-1]+1]));assert len(j)==j[-1]-j[0]+1;print('%s: r = %8.5g - %8.5g , S = %.2e ; largest strips: %s'%(t,rk[j[0]],rk[j[-1]+1],S.sum(),' '.join('%.4g:%.1e'%(rk[k],S[k]) for k in np.argsort(S)[::-1][:4])))
assert abs(use[0][0]-1)<1e-12 and all(abs(a[1]/b[0]-1)<1e-9 for a,b in zip(use[:-1],use[1:])),use
print('S = %.3e ; allowed for kappa = 0.02 , kappa\' = 0.001: %.3e'%(tot,.02*.001*.3*.04))
