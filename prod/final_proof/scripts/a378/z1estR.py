"""870: GKL estimate of ||I - A3 J|| (true k-coupled reduced J, phase row on), A3 = 868's two-level + outer deflation."""
import os,sys,glob,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as spla,redT,gc as _g
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
cidx=np.load('/tmp/gam/Jc3/cidx.npy')
if not os.path.exists('/tmp/gam/Jc3/Eext.npz'):
    os.environ['RED_ORTH_BLOCKS']='1';R2=Reduced(S,r_d=8.0,M_in=24,n=16,s=1.2,m0=8,log=lambda m:None);os.environ['RED_ORTH_BLOCKS']='0'
    E=sp.load_npz('/tmp/gam/Jc3/E.npz').tocsc();ext=np.r_[cidx,R2.N-1];sp.save_npz('/tmp/gam/Jc3/Eext.npz',E[:,ext].tocsr());del E,R2;_g.collect()
Ex=sp.load_npz('/tmp/gam/Jc3/Eext.npz').tocsr();ExT=Ex.T.tocsr()
LUs=spla.splu(sp.load_npz('/tmp/gam/Jc3/Jc.npz').tocsc());print('coarse ok',Ex.shape,flush=True)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];R.build_pc(R.red(gc.pack_x(c0,Om_,S)));yv=R.red(x);xf=R.full(yv)
J=lambda v:R.Jv(yv,v);JT=lambda w:redT.JredT(R,xf,w,S);P=R.pc_apply;PT=lambda w:redT.pcT(R,w)
U=np.concatenate([np.load(f) for f in sorted(glob.glob('/tmp/gam/Ubad_*.npy'))],axis=1);U,_=np.linalg.qr(U)
E1=np.linalg.inv(U.T@np.column_stack([J(U[:,i]) for i in range(U.shape[1])]))
Q=lambda v:U@(E1@(U.T@v));QT=lambda v:U@(E1.T@(U.T@v))
Cc=lambda r:Ex@LUs.solve(ExT@r);CcT=lambda r:Ex@LUs.solve(ExT@r,trans='T')
Af=lambda v:(lambda pv:Q(v)+pv-Q(J(pv)))(P(v));AfT=lambda w:QT(w)+PT(w)-PT(JT(QT(w)))
A2=lambda r:(lambda cr:cr+Af(r-J(cr)))(Cc(r));A2T=lambda w:(lambda aw:CcT(w)+aw-CcT(JT(aw)))(AfT(w))
H3=np.load('/tmp/gam/arnA2.npz')['H'];m3=H3.shape[1];ev3,Y3=np.linalg.eig(H3[:m3,:m3]);s3=(abs(1-ev3)>1.3)|(ev3.real<0.05)|(abs(ev3)<0.35)
W3=np.load('/tmp/gam/arnA2_V.npy')[:m3].astype(float).T@Y3[:,s3];M3=np.c_[W3.real,W3.imag];U3,_=np.linalg.qr(M3);U3=U3[:,:np.linalg.matrix_rank(M3)]
E3=np.linalg.inv(U3.T@np.column_stack([J(U3[:,i]) for i in range(U3.shape[1])]))
Q3=lambda v:U3@(E3@(U3.T@v));Q3T=lambda v:U3@(E3.T@(U3.T@v))
A3=lambda r:(lambda q:q+A2(r-J(q)))(Q3(r));A3T=lambda w:(lambda a2:Q3T(w)+a2-Q3T(JT(a2)))(A2T(w))
B=lambda v:v-J(A3(v));BT=lambda w:w-A3T(JT(w))
rng=np.random.default_rng(5);u=rng.standard_normal(R.N);v=rng.standard_normal(R.N)
print('dot test B: %.8e %.8e'%(v@B(u),BT(v)@u),flush=True)
# GKL
m=int(os.environ.get('MG',10));p=rng.standard_normal(R.N);p/=np.linalg.norm(p);al=[];be=[];q_prev=np.zeros(R.N);bet=0;Ps=[p];Qs=[];t=time.time()
for j in range(m):
    q=B(p)-bet*q_prev
    for qq in Qs: q-=(qq@q)*qq
    a=np.linalg.norm(q);q/=a;Qs.append(q);al.append(a)
    p_=BT(q)-a*p
    for pp in Ps: p_-=(pp@p_)*pp
    bet=np.linalg.norm(p_);p=p_/bet;Ps.append(p);be.append(bet);q_prev=q
    Bd=np.diag(al)+np.diag(be[:-1],1);s=np.linalg.svd(Bd,compute_uv=False)
    print('GKL %d %.0fs  sigma_max est %.4f  next %.4f'%(j+1,time.time()-t,s[0],s[1] if len(s)>1 else 0),flush=True)
