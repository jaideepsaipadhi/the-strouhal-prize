# compares mode files (first one is the reference): V-norms by radius of the fields and of the differences, with the cut-off chi
import sys,os
exec(open('cert9.py').read().split("if __name__=='__main__':\n    log(")[0])
FL_=os.environ['CMP'].split(',');A=[SplF(f) for f in FL_];CH=ChiF(*[float(v) for v in np.load(FL_[0])['chi']]) if 'chi' in np.load(FL_[0]).files else (lambda r:np.ones_like(r));ED=[1,10,48,150,450,1000,3000,1e9];N_=np.zeros((len(A),len(ED)-1,n));P=np.zeros((len(A),len(ED)-1,n))
for e0 in range(0,ne,20):
    e1=min(ne,e0+20);l0,l1=e0*NQ,e1*NQ
    if G.r[l0,0]>2e4: break
    X=[]
    for f in A: Xr=np.zeros((n,3,max(KS)+1,l1-l0,G.ns));Xi=np.zeros_like(Xr);f.add(l0,l1,Xr,Xi,True);X.append(np.concatenate([Xr[:,2]*np.r_[1.,[2**.5]*max(KS)][:,None,None],Xi[:,2]*2**.5],1))
    w=(G.dA[l0:l1]*2*nu*CH(G.rho[l0:l1])[:,None]);ie=np.searchsorted(ED,G.r[l0:l1,0],side='right')-1
    for a in range(len(A)):
        d=X[a]-(X[0] if a else 0)
        for t in np.unique(ie): m=ie==t;N_[a,t]+=(d[:,:,m]**2*w[m]).sum((1,2,3));P[a,t]+=(X[0][:,:,m]*X[a][:,:,m]*w[m]).sum((1,2,3))
print('harmonics',KS,': |m|_V of the reference, fields 0..11:',np.round(np.sqrt(N_[0].sum(0))[:12],4))
for a in range(1,len(A)):
    print(FL_[a],': |difference|_V times beta^1/2, by field:',' '.join('%.1e'%v for v in np.sqrt(N_[a].sum(0))*SB));print('    unweighted, fields 0..11',' '.join('%.1e'%v for v in np.sqrt(N_[a].sum(0))[:12]))
    for i in (0,1,3): print('    field %d by radius: '%i+' '.join('%g:%.1e'%(ED[t],N_[a,t,i]**.5) for t in range(len(ED)-1)))
