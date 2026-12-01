import numpy as np, scipy.sparse as sp
exec(open('/tmp/strip_op.py').read())
Om_,K_,Nd=np.load('/tmp/mono_meta.npy'); Nd=int(Nd.real)
Md=sp.load_npz('/tmp/mono_M.npz').tocsr(); Ad={q:sp.load_npz('/tmp/mono_A%d.npz'%q).tocsr() for q in range(-K,K+1)}
n=37; Mm=48; mv=np.arange(-Mm,Mm+1); R=12.0
# basis values at r=12: psi=c16, psi'=0.251 c17, psi''=0.063 c18 (verified)
import os,sys; sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal'); os.environ['GAL_R']='12'
import gal_core as gcm; bb=gcm.make_basis(6,8); E0,E1,E2=[bb.eval(np.array([R]),d)[0] for d in range(3)]
Ns=N
# strip grid coords
Xs=np.repeat(x,ny); Ys=np.tile(y,nx); area=hx*hy
# (1) row-A exterior source: S[m, node] = (R d/dr + |m|) psi_v,m at r=R from strip omega
th=np.linspace(0,2*np.pi,256,endpoint=False); px=R*np.cos(th); py=R*np.sin(th)
dX=px[:,None]-Xs[None,:]; dY=py[:,None]-Ys[None,:]; r2=np.maximum(dX**2+dY**2,area/np.pi)
G=-np.log(r2)/(4*np.pi)*area                     # psi_v = -(1/2pi) log|p-q| * omega * area
Gr=-(dX*np.cos(th)[:,None]+dY*np.sin(th)[:,None])/r2/(2*np.pi)*area   # d/dr of G
F=np.exp(-1j*mv[:,None]*th[None,:])/len(th)     # m-projection
S=R*(F@Gr)+np.abs(mv)[:,None]*(F@G)             # (97, Ns)
# (2) inflow: strip omega at (12, y_j) = zeta_disc(r=12, theta_j)
thj=np.arctan2(y,12.0); zeta_row=-(E2+E1/R)        # radial part, minus the m^2 term added per m
Ein=sp.lil_matrix((ny,Nd),dtype=complex)
for jj in range(ny):
  for im,m in enumerate(mv):
    vec=(zeta_row + (m*m/R**2)*E0)*np.exp(1j*m*thj[jj])
    base=im*n; nzc=np.nonzero(vec)[0]
    for c_ in nzc: Ein[jj,base+c_]=vec[c_]
np.savez('/tmp/cpl_static.npz',S=S); sp.save_npz('/tmp/cpl_Ein.npz',Ein.tocsr())
print('S',S.shape,'|S| %.3e'%abs(S).max(),'Ein nnz',Ein.nnz)
