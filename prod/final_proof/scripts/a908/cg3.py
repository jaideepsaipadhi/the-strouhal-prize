"""908: assemble the global certificates: interior x_i = y0_i + sum_j C_ji y_j (g1 basis), exterior X_i likewise (outer splines).  Writes /tmp/w907/all_glob/x_XX.npz (for certres_all.py) and /tmp/w908/Xout.npz"""
import sys,os;sys.path.insert(0,'.')
import numpy as np
from svdg import *
rd=lambda f:np.array([pack(a,b) for a,b in zip(*(np.load(f)[t] for t in ('gA','gB')))])
B=rd('/tmp/w908/g0.npz');G=np.concatenate([np.load('/tmp/w908/G1.npz')['G'],np.load('/tmp/w908/G2.npz')['G']]);T=np.concatenate([rd('/tmp/w908/g1.npz'),rd('/tmp/w908/g2.npz')]);A=(G-T).T;C,*_=np.linalg.lstsq(A,B.T,rcond=None);R=B.T-A@C;print('defect of the interface equation',(np.linalg.norm(R,axis=0)/np.linalg.norm(B,axis=1)).round(4))
print('spectrum of T on the span',np.sort_complex(np.linalg.eigvals(np.linalg.lstsq(G.T,T.T,rcond=None)[0])).round(3))
Y=[np.load('/tmp/w908/y%d_%02d.npz'%(b,j)) for b,n in ((1,6),(2,4)) for j in range(n)];yc=[y['c'] for y in Y];yo=[float(y['dOm']) for y in Y];X0=np.load('/tmp/w908/g0.npz')['X'];XY=np.concatenate([np.load('/tmp/w908/g1.npz')['X'],np.load('/tmp/w908/g2.npz')['X']]);os.makedirs('/tmp/w907/all_glob',exist_ok=True);dO=[]
for i in range(len(B)):
    z=np.load('/tmp/w907/all_full/x_%02d.npz'%i);c=z['c']+sum(C[j,i]*yc[j] for j in range(len(yc)));o=float(z['dOm'])+sum(C[j,i]*yo[j] for j in range(len(yo)));dO.append(o);np.savez('/tmp/w907/all_glob/x_%02d.npz'%i,c=c,dOm=o,phi=z['phi'])
np.savez('/tmp/w908/Xout.npz',X=X0+C.T@XY,dOm=np.array(dO));print('dOm',np.round(dO,2))
