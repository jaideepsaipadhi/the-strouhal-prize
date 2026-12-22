import os,sys;os.environ.update(GAL_R='48',GAL_BC_M0='DTN',GAL_RE='50')
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c,Om=gc.unpack_x(x,S)
C=gc.get_core(S) if hasattr(gc,'get_core') else None
if C is None:
    R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16);C=R.C
K,M=C.K,C.M;Nt=64;Nth=720
Nr=int(sys.argv[1]) if len(sys.argv)>1 else 320
s=np.linspace(0,1,Nr);r=1+ (np.exp(5.2*s)-1)/(np.exp(5.2)-1)*46.9   # clustered at the wall
E=[np.asarray(C.basis.eval(r,d)) for d in range(3)];bm=gc.base_modes(r)
P=[np.tensordot(c,E[d],axes=([2],[1])) for d in range(3)]   # (2K+1,2M+1,nr)
for d in range(3):
    for m,g in bm.items(): P[d][K,M+m]+=g[d]
k=np.arange(-K,K+1);m=np.arange(-M,M+1)[None,:,None];ri=1/r[None,None,:]
def phys(F):
    G=np.zeros((Nt,Nth,Nr),complex)
    for i,kk in enumerate(k):
        G[kk%Nt][m[0,:,0]%Nth]=F[i]
    return (np.fft.ifft2(G,axes=(0,1))*Nt*Nth).real.astype(np.float32)
p0,p1,p2=P;im=1j*m
ur=phys(im*p0*ri);ut=phys(-p1)
a=phys(im*(p1*ri-p0*ri**2))                    # d_r u_r
b=phys(-p2)                                    # d_r u_th
cc=phys(-m**2*p0*ri**2+p1*ri)                  # (d_th u_r-u_th)/r
print('wall',abs(ur[:,:,0]).max(),abs(ut[:,:,0]).max(),'far U',np.sqrt(ur**2+ut**2)[:,:,-1].max())
sh=(b+cc)/2;w=(b-cc)/2
U=np.sqrt((ur**2+ut**2).max(0));st=np.sqrt((a**2+sh**2)).max(0)
gf=np.sqrt((a**2+sh**2))+abs(w);G=gf.max(0)
af=a-a.mean(0);sf=sh-sh.mean(0);g=(np.sqrt(af**2+sf**2)+abs(w)).max(0)     # ||grad U - Sbar||_op = |S'|+|W|
print('sup U %.3f strain %.3f gradU %.3f  g=|gradU-Sbar| %.3f'%(U.max(),st.max(),G.max(),g.max()))
for rr in (1.05,1.1,1.25,1.5,2,3,5,10,20,40):
    i=np.argmin(abs(r-rr));print('r %.2f U %.2f s %.2f g %.2f  U*sqrt(s/nu)/Om %.1f'%(r[i],U[:,i].max(),st[:,i].max(),g[:,i].max(),(U[:,i]*np.sqrt(st[:,i]/.04)).max()/Om))
np.savez('/tmp/tail/f.npz',r=r,U=U,s=st,g=g,G=G,Om=Om)
