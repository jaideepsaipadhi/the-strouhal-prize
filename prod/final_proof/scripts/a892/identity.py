# check: Re<Z.grad u + (grad Z)u,(lam+i)u> = Im-part identity with A-lam B, lam S_A+S_B, W_A-lam W_B  (div-free Z complex, u complex, torus)
import numpy as np
n=48;rng=np.random.default_rng(1);k=np.fft.fftfreq(n,1/n);kx,ky=np.meshgrid(k,k,indexing='ij')
d=lambda f,a:np.fft.ifft2(1j*(kx if a==0 else ky)*np.fft.fft2(f))
def df(c):
    h=(rng.standard_normal((n,n))+1j*rng.standard_normal((n,n)))*(kx**2+ky**2<c**2);p=np.fft.ifft2(h)*n;return np.array([d(p,1),-d(p,0)])
ip=lambda a,b:np.sum(a*b.conj())/n**2
for t in range(4):
    Z=df(5);u=df(7);lam=rng.uniform(1,6);A,B=Z.real,Z.imag
    gu=np.array([[d(u[i],j) for j in (0,1)] for i in (0,1)]);gZ=np.array([[d(Z[i],j) for j in (0,1)] for i in (0,1)])
    lhs=(ip(np.einsum('jab,ijab->iab',Z,gu)+np.einsum('ijab,jab->iab',gZ,u),(lam+1j)*u)).real
    sy=(gZ+gZ.transpose(1,0,2,3))/2;an=(gZ-gZ.transpose(1,0,2,3))/2
    q=lambda M:ip(np.einsum('ijab,jab->iab',M,u),u)
    rhs=(-1j*ip(np.einsum('jab,ijab->iab',A-lam*B,gu),u)).real+q(lam*sy.real+sy.imag).real+(-1j*q(an.real-lam*an.imag)).real
    print('%.6e %.6e'%(lhs,rhs))
