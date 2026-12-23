"""usage: gmis.py gused.npz gnew.npz : closure mismatch per row, harmonic and |m| band"""
import sys,numpy as np
a,b=np.load(sys.argv[1]),np.load(sys.argv[2])
def g(z,n,K,M):
    c=z[n];k,m=int(z['K']),int(z['M']);o=np.zeros((2*K+1,2*M+1),complex);p,q=min(k,K),min(m,M);o[K-p:K+p+1,M-q:M+q+1]=c[k-p:k+p+1,m-q:m+q+1];return o
K,M=6,240;m=np.arange(-M,M+1);w=1/np.maximum(abs(m),1);B=[(0,0),(1,1),(2,4),(5,12),(13,40),(41,128),(129,240)]
for n in ('gA','gB'):
    x,y=g(a,n,K,M),g(b,n,K,M);d=y-x;print('%s |new| %.2e  |diff| %.2e  weighted by 1/|m| %.2e'%(n,np.linalg.norm(y),np.linalg.norm(d),np.linalg.norm(d*w)));print('   |m| bands',B)
    for k in range(4): print('   k=%d diff: '%k,' '.join('%.1e'%np.linalg.norm(d[K+k][(abs(m)>=u)&(abs(m)<=v)]) for u,v in B),'  | new: ',' '.join('%.1e'%np.linalg.norm(y[K+k][(abs(m)>=u)&(abs(m)<=v)]) for u,v in B))
print('Om used %.9f new %.9f'%(a['Om'],b['Om']))
