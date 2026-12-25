import numpy as np,sys
# real-linear SVD of the closure data (one-sided harmonics, k>0 weighted by sqrt 2), row B scaled by SB; column i weighted by sqrt(beta_i)
SB=20.
def pack(gA,gB):
    KO=(gA.shape[0]-1)//2;a=np.concatenate([gA[KO:],SB*gB[KO:]],0)*np.tile(np.r_[1.,np.full(KO,2**.5)],2)[:,None];return np.concatenate([a.real.ravel(),a.imag.ravel()])
def unpack(v,KO,M):
    n=2*(KO+1)*(2*M+1);a=(v[:n]+1j*v[n:]).reshape(2*(KO+1),2*M+1)/np.tile(np.r_[1.,np.full(KO,2**.5)],2)[:,None];gA,gB=a[:KO+1],a[KO+1:]/SB;f=lambda g:np.concatenate([np.conj(g[:0:-1,::-1]),g]);return f(gA),f(gB)
if __name__=='__main__':
    z=np.load('/tmp/w908/g0.npz');MZ=np.load('/tmp/w907/c2d_full.npz');be=np.sqrt(np.maximum(float(MZ['eta'])-MZ['lam'][:21],0));P=np.array([pack(a,b) for a,b in zip(z['gA'],z['gB'])]);a,b=unpack(P[0],3,int(z['M']));print('roundtrip',abs(a-z['gA'][0]).max(),abs(b-z['gB'][0]).max())
    s=np.linalg.svd(P*be[:,None],compute_uv=False);print('singular values (weighted):',(s/s[0]).round(5));s=np.linalg.svd(P/np.linalg.norm(P,axis=1)[:,None],compute_uv=False);print('normalised rows:',(s/s[0]).round(5))
