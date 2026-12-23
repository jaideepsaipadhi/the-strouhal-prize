"""894: exact mean-flow blocks at every harmonic from ONE probing pass.
J0_k = A0 + k*D on each parity class (affine to 1e-16, all k), except trace rows ti0 (m!=0) and ti1, which are the explicit closure rows of k.
Trial basis per dof: V_j (orthonormal, parity class); test T_j = V_j with the m=0 entry doubled (inner product of gal's packed layout)."""
import os,sys;os.environ.update(GAL_R='48',GAL_BC_M0='DTN',GAL_RE='50');os.environ.setdefault('RED_ORTH_BLOCKS','1')
SC=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));sys.path[:0]=[SC+'/a378',SC+'/gal']
os.environ.setdefault('GAL_BC_G',SC+'/../data/session_1127/g48_M176.npz')
from galred import *
import numpy as np,scipy.sparse as sp,gal_jac as GJ,gal_fourier as gf,time
KO=10;SPEC=os.environ.get('SPEC','6,10,176,%d,G8:2:24:3,Z8.0:96');SPEC0='6,10,176,%d,G8:2:24:3,Z8.0:96';OUT=os.environ.get('B894','/tmp/b894');os.makedirs(OUT,exist_ok=True)
XF=SC+'/../data/session_1127/R48M176/orbit.npz'
def orbit(K):
    if SPEC!=SPEC0: z=np.load(OUT+'/orbit_init.npz');return padK(z['c'],K),float(z['Om'])      # new grid: interpolated by newgrid.py
    x=np.load(XF)['x'];c,Om=gc.unpack_x(x,SPEC%KO);cp=np.zeros((2*K+1,)+c.shape[1:],complex);q=min(K,KO);cp[K-q:K+q+1]=c[KO-q:KO+q+1]
    assert abs(gc.NU-.04)<1e-15;return cp,Om
def bases(R):
    """{0: even k, 1: odd k}: list of V_j (nm x d_j)"""
    B={0:[],1:[]};ca={}
    for Wj in R.W:
        for s in (0,1):
            if (id(Wj),s) not in ca:
                Z=.5*(Wj+(1 if s else -1)*Wj[::-1]);U,sv,_=np.linalg.svd(Z,full_matrices=False);V=U[:,sv>1e-9*sv.max()]
                if (np.count_nonzero(abs(Wj)>0)==Wj.shape[1]):          # Fourier band: exact +-m pairs, keep sparse
                    M=Wj.shape[0]//2;ms=[m for m in range(M+1) if abs(Wj[M+m]).any() and (m>0 or s)]
                    V=np.zeros((2*M+1,len(ms)),complex)
                    for i,m in enumerate(ms):
                        if m==0: V[M,i]=1
                        else: V[M+m,i]=2**-.5;V[M-m,i]=(1 if s else -1)*2**-.5
                ca[id(Wj),s]=V
            B[s].append(ca[id(Wj),s])
    return B
def offs(V): return np.concatenate([[0],np.cumsum([v.shape[1] for v in V])])
def testm(V): 
    T=[];ca={}
    for v in V:
        if id(v) not in ca: t=v.copy();t[t.shape[0]//2]*=2;ca[id(v)]=t
        T.append(ca[id(v)])
    return T

def conjV(V0):
    """k=0 basis: columns of V0-span closed under c -> conj(c[-m]) made exactly symmetric.  Returns (V2 list, Q list) with V2 = V0 Q up to the (tiny) discarded leakage.  In V2 real coordinates <=> real field."""
    ca={};V2=[];Q=[]
    for v in V0:
        if id(v) not in ca:
            F=np.conj(v[::-1]);U,sv,Wh=np.linalg.svd(F-v@(v.conj().T@F));q=Wh.conj().T        # F conj-linear image of columns
            pad=np.concatenate([sv,np.zeros(v.shape[1]-len(sv))]);w=v@np.conj(q[:,pad<1e-4])                # columns whose image stays in the span
            Y=np.concatenate([w+np.conj(w[::-1]),1j*(w-np.conj(w[::-1]))],1)                                 # symmetric combinations, real span
            R=np.concatenate([Y.real,Y.imag]);U,sg,_=np.linalg.svd(R,full_matrices=False);r=w.shape[1]
            assert sg[r-1]>.5 and (len(sg)==r or sg[r]<1e-3),(sg[r-1],sg[r] if len(sg)>r else 0)
            b=U[:v.shape[0],:r]+1j*U[v.shape[0]:,:r];b=.5*(b+np.conj(b[::-1]));b=b@np.linalg.inv(np.linalg.cholesky((b.conj().T@b).real)).T
            ca[id(v)]=(b,v.conj().T@b)
        V2.append(ca[id(v)][0]);Q.append(ca[id(v)][1])
    return V2,Q

def padK(c,K):
    q=(c.shape[0]-1)//2;o=np.zeros((2*K+1,)+c.shape[1:],complex);p=min(q,K);o[K-p:K+p+1]=c[q-p:q+p+1];return o
