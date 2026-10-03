"""step-1 check: hres.residual on the Fourier orbit == def350-style curlF0 (k=0), per theta-mode, at a few radii."""
import sys, os, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); G=os.path.join(os.path.dirname(HERE),'gal'); sys.path[:0]=[HERE,G]
import gal_newton as gn, gal_core as gc, gal_fourier as gf, gal_bc as gb
from hres import residual, base_psi_d
ORB=sys.argv[1]; x,meta,arr=gn.load_checkpoint(ORB,arrays=True); S=meta['size'] if isinstance(meta.get('size'),str) else meta['size']['spec']
gn.set_re(65); core=gc._core_for(S); c,Om=gc.unpack_x(x,S); c=np.asarray(c); K,M=core.K,core.M; b=core.basis; nu=core.nu
NT=8*M+8; th=2*np.pi*np.arange(NT)/NT; E=np.exp(1j*np.outer(th,np.arange(-M,M+1)))
mm=np.arange(-M,M+1)
for r in (10.0,50.0,150.0):
    rr=np.array([r]); ps=[np.tensordot(c,b.eval(rr,d),axes=([2],[1]))[:,:,0] for d in range(5)]
    psd=[ps[d]@E.T for d in range(5)]
    R=residual(psd,r,K,Om,nu,NT,base=base_psi_d(r,NT,gb))
    # reference: def350 curlF0 formula in coefficient space
    for d in range(5):
        g=gb.psi_base_radial(rr,d)[0]; ps[d][K,M+1]+=g/2j; ps[d][K,M-1]+=-g/2j
    m=mm[None,:].astype(float); ri=1/r; p0,p1,p2,p3,p4=ps
    ur=1j*m*p0*ri; ut=-p1; zz=-(p2+p1*ri-m**2*p0*ri**2); z1=-(p3+p2*ri-p1*ri**2-m**2*p1*ri**2+2*m**2*p0*ri**3)
    z2=-(p4+p3*ri-2*p2*ri**2+2*p1*ri**3-m**2*p2*ri**2+4*m**2*p1*ri**3-6*m**2*p0*ri**4)
    adv=gf.product(ur[...,None],z1[...,None],0,2*M)+gf.product((ut*ri)[...,None],(1j*m*zz)[...,None],0,2*M)
    ref=adv[0,:,0].copy(); ref[M:3*M+1]+=-nu*(z2+z1*ri-m**2*zz*ri**2)[K]
    mine=np.fft.fft(R[K])/NT; m2=np.arange(-2*M,2*M+1); mine=mine[m2%NT]
    print(f"r={r}: |ref| {np.abs(ref).max():.3e}  max diff {np.abs(mine-ref).max():.2e}")
