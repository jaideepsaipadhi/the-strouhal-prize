"""915: explicit potential tails for the harmonics 4 and 5.  XU45.npz (cert9.py, DUMPX): spline responses to the tails r^-n of the harmonics 3-5 ; the coefficients are fitted so that the spline part vanishes near the end of the harmonic (as in cert9.py for the harmonics 1-3)"""
import numpy as np
W='/tmp/w915/';u=np.load(W+'XU45.npz',allow_pickle=True);U,Rl,wt=u['U0'],u['Rl'],u['wt'];un=[str(v) for v in u['unit']];print(U.shape,un);F=dict(np.load(W+'zF.npz'));c=F['c'].astype(float);z=np.load(W+'ws28.npz');nx=c.shape[2];xi=u['xi'];tj=np.pi*((np.arange(nx)+.5)/nx)
import ast
un=[ast.literal_eval(v) for v in un];RE={4:470.,5:355.};ci={3:[0,1],4:[2,3],5:[4,5]};tc=np.concatenate([F['tc'][:35],np.zeros((35,4),complex)],1);new=c.copy()
q=[a for a,(t,j,im) in enumerate(un) if int(z['tk'][j]) in (4,5)];A=[];b=[]
for k in (4,5):
    m=(Rl>.7*RE[k])&(Rl<RE[k]);w=wt[m][:,None,None]*(np.arange(nx)>nx*.12)[None,:,None];A.append((U[m][:,:,ci[k]][...,q]*w[...,None]).reshape(-1,len(q)));b.append(-(c[:,m][:,:,:,ci[k]]*w[None]).reshape(35,-1).T)
sc=[1/np.maximum(np.linalg.norm(v,axis=0),1e-300) for v in b]
P=np.zeros((35,len(q)))
for i in range(35): AA=np.concatenate([a*s[i] for a,s in zip(A,sc)]);bb=np.concatenate([v[:,i]*s[i] for v,s in zip(b,sc)]);sA=np.linalg.norm(AA,axis=0);P[i]=np.linalg.lstsq(AA/sA,bb,rcond=1e-11)[0]/sA
new=c+np.tensordot(P,U[...,q],(1,3))
for a,s in enumerate(q): t,j,im=un[s];tc[:,j]+=P[:,a]*(1j if im else 1.)
for k in (4,5):
    m=(Rl>.7*RE[k])&(Rl<RE[k]);g=lambda C:np.sqrt((C[:,m][:,:,:,ci[k]]**2).sum((1,2,3)));print('k=%d: spline part near the end, after / before'%k,(g(new)/g(c)).round(3)[[0,7,21,28,29,30,31,32,33,34]],' before',np.array2string(g(c)[[0,7,31,32,33,34]],precision=1))
print('|tc| k=4 n=1:',np.array2string(abs(tc[:,10]),precision=1,max_line_width=250));print('|tc| k=5 n=1:',np.array2string(abs(tc[:,12]),precision=1,max_line_width=250));print('largest change of the splines %.1e'%abs(new-c).max())
F['c']=new;F['tc']=tc;np.savez(W+'tF.npz',**F)
for f,g_ in (('zA','tA'),('xD3','tD'),('xE3','tE'),('zZ','tZ')): d=dict(np.load(W+f+'.npz'));d['tc']=np.concatenate([d['tc'][:35],np.zeros((35,4),complex)],1);d['c']=d['c'][:35];np.savez(W+g_+'.npz',**d)
