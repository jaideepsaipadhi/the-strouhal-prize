"""best-approximation error of the full-gal orbit (b894 K26, |m|<=176) by W(m0,n,s) at radius r: grad-vorticity density sqrt(int |grad w|^2 dtheta) lost, summed over k; and total estimate over r>8"""
from common import *
import hbasis as hb
C0=gc._core_for(SPEC0%1);c=np.load('/tmp/b894/orbit_K26.npz')['c'];K0=26;M=176;ms=np.arange(-M,M+1)[:,None];NT=1024;th=2*np.pi*np.arange(NT)/NT;thc=th-2*np.pi*(th>np.pi);FE=np.exp(-1j*np.outer(ms[:,0],th))/NT
rs=[9,13,17,21,25,31,37,43,47.];wr=[4,4,4,4,5,6,6,5,2]
P=[]
for r in rs:
    p=[np.einsum('kmj,j->km',c[K0:K0+12],np.asarray(C0.basis.eval(np.array([float(r)]),d))[0]).T for d in range(4)];P.append(p)
def lost(r,p,m0,n,s,rc=None):
    a=[]
    B=hb.basis_rderivs(rc or r,thc,m0,n,s,.04)[0]@FE.T;U,sv,_=np.linalg.svd(B.T,full_matrices=False);W=U[:,sv>1e-10*sv[0]];q=[x-W@(W.conj().T@x) for x in p]
    z=q[2]+q[1]/r-ms**2*q[0]/r**2;z1=q[3]+q[2]/r-q[1]/r**2-ms**2*q[1]/r**2+2*ms**2*q[0]/r**3;w=np.array([1]+[2]*11);return np.sqrt(((abs(z1)**2+abs(ms*z/r)**2).sum(0)*w).sum()*2*np.pi*r),W.shape[1]
L=[(16,56,1.2),(16,64,1.2),(16,72,1.2),(10,72,1.2),(10,80,1.2),(16,64,1.1),(16,72,1.1),(16,80,1.1),(16,72,1.3),(16,80,1.3),(16,64,1.3),(16,88,1.3)]
print('(m0,n,s)        dim   total | per r',rs)
for a in L:
    v=[lost(r,p,*a) for r,p in zip(rs,P)];print(str(a).ljust(15),v[4][1],'%.1e |'%np.sqrt(sum(x[0]**2*w for x,w in zip(v,wr))),' '.join('%.0e'%x[0] for x in v))
