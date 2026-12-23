import os,sys
MF=int(sys.argv[1]);p=int(sys.argv[2]);os.environ['GAL_BC_G']='/tmp/g48_M%d.npz'%MF;NEW=bool(os.environ.get('NEWG'))
from common import *
S=(os.environ.get('NEWG','8').split(',')[0]+',%d,%d,1,'+os.environ.get('GR','G8:2')+',Z8.0:%s' if NEW else '6,%d,%d,1,G8:2:24:3,Z8.0:%s')%(p,MF,sys.argv[3]);C=gc._core_for(S);z=np.load(OUT+'/fine_p%d_M%d_K%s.npz'%(p,MF,sys.argv[4]));R=z['R'];n=C.n;rq,wq=np.asarray(C.rq),np.asarray(C.wq);E=z['E']*.04      # E = Stokes field with A E = projected residual
el=C.basis.elems;am=abs(np.arange(-MF,MF+1));b=[(0,15),(16,47),(48,96),(97,128),(129,176),(177,208),(209,240),(241,272),(273,304)];T=np.zeros((len(el),len(b)));kk=np.zeros((len(el),4))
ei=np.array([next(i for i,e in enumerate(el) if e[0]-1e-12<=r<=e[1]) for r in rq])
for a in range(0,len(rq),16):
    r=rq[a:a+16];Ar,At=C.test_fields(r)
    for k in range(min(14,E.shape[0])):
        q=(abs(np.einsum('mrj,mj->mr',Ar,E[k]))**2+abs(np.einsum('mrj,mj->mr',At,E[k]))**2)*(2*np.pi*wq[a:a+16]*r)*(2 if k else 1)
        for i in range(len(r)):
            for t,(u,v) in enumerate(b): T[ei[a+i],t]+=q[(am>=u)&(am<=v),i].sum()
            kk[ei[a+i],min(k//3,3)]+=q[:,i].sum()
print('total %.3e'%np.sqrt(T.sum()));print('cell            '+' '.join('%9s'%('%d-%d'%x) for x in b)+'  | k 0-2 3-5 6-8 9+')
for e,t,q in zip(el,T,kk): print('[%5.2f,%5.2f] '%tuple(e),' '.join('%9.1e'%np.sqrt(x) for x in t),' |',' '.join('%.0e'%np.sqrt(x) for x in q))
