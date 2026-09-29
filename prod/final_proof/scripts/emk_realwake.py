# 125: real Re=65 orbit (dnsval/pol_k16, Galerkin 16,10,48,16, r in [1,100]) -> wake harmonic sups |w_j| vs r
# and centreline mean deficit vs the Oseen plug-in (F=1.36) used in 113/122.  float, IND.
import sys,json,numpy as np
sys.path.insert(0,'gal'); import gal_core as gc, gal_fourier as gf
d=np.load('/root/cyl/dnsval/pol_k16.npz'); x=d['x']; size='16,10,48,16'
gc.set_re(65.0); C=gc._core_for(size); c,Om=gc.unpack_x(x,size)
K,M=C.K,C.M; print('K,M,Om',K,M,Om,'R',C.R)
rs=np.array([10.,20,30,50,70,90,99.])
ur,ut,_,_=C.fields(c,rs); br,bt,_,_=C.base_fields(rs); Ur,Ut=ur+br,ut+bt
Nth=1024; th=2*np.pi*np.arange(Nth)/Nth
m=gf.mvec(M)
def phys(a):  # (2M+1,nr)->(Nth,nr) complex (per time harmonic)
    return np.einsum('mr,tm->tr',a,np.exp(1j*np.outer(th,m)))
nu=2/65; out={}
for j in range(0,5):
    fr=phys(Ur[K+j]); ft=phys(Ut[K+j])
    ux=fr*np.cos(th)[:,None]-ft*np.sin(th)[:,None]; uy=fr*np.sin(th)[:,None]+ft*np.cos(th)[:,None]
    if j==0: ux=ux-1
    amp=np.sqrt(abs(ux)**2+abs(uy)**2)*(1 if j==0 else 2)   # |w_j|+|w_-j| for j>0
    out[j]=amp.max(0).tolist()
    print('j',j,' sup_theta |w_j|(r) at r=',rs.tolist(),':',np.round(amp.max(0),4).tolist())
    if j==0:
        cl=ux[0].real; print('   centreline u1-1:',np.round(cl,4).tolist())
        for F in (1.36,1.391):
            A=F/np.sqrt(4*np.pi*nu); print('   Oseen F=%.3f  -A/sqrt(x)+F/(2pi x):'%F,np.round(-A/np.sqrt(rs)+F/(2*np.pi*rs),4).tolist())
json.dump({'r':rs.tolist(),'sup_w':out,'Omega':float(Om)},open('emk_realwake.json','w'),indent=1)
