import re
s=open('/tmp/w915/tl2.py').read().split("ev,Q=np.linalg.eigh(G)")[0].replace("R=((1,20,30),(20,120,60),(120,600,80))","R=((1,20,12),(20,120,20),(120,600,30),(600,2600,12))").replace("G+=np.einsum('aichk,ajchk,hk->ij',U,U,d,optimize=True)","G+=np.einsum('aichk,ajchk,hk->ij',U,U,d,optimize=True);kk=np.array([(c+1)//2 for c in range(11)])**2.;GT+=np.einsum('aichk,ajchk,hk,c->ij',U,U,d,kk,optimize=True)").replace("G=np.zeros((35,35));","G=np.zeros((35,35));GT=np.zeros((35,35));")
exec(s)
w_=sum(np.load(W+f+'.npz')['w'][:35] for f in ('xA1','xF1','xD1','xE1'))*SB;ev,Q=np.linalg.eigh(G);C=Q[:,::-1]
print('singular values of X',np.sqrt(ev[::-1][:5]),' of d_tau X',np.sqrt(np.linalg.eigvalsh(GT)[::-1][:5]));print('delta of the leading directions',(C.T@w_)[:6],'rest',np.linalg.norm((C.T@w_)[2:]))
from scipy.optimize import minimize
# max over |c|=1 of |delta(c)| C0^-1/2 |d_tau X c|
f=lambda c:-(abs(c@w_)*22.36*np.sqrt(c@GT@c))/(c@c);b=max((-minimize(f,np.random.default_rng(i).normal(size=35)*np.where(np.arange(35)<35,1,1)).fun for i in range(6)));print('max |delta| C0^(-1/2) |d_tau X c| = %.3e'%b)
np.savez('/tmp/w915/gram.npz',G=G,GT=GT,d=w_)
