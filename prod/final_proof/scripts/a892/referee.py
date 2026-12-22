# Direct test: smallest eigenvalue of Herm[(lam-i)*(advection+stretching)] + lam*nu*<zeta,zeta> w.r.t. <u,u>, tail harmonics k0..k0+nk-1
# (i k Omega part removed: contributes exactly k*Omega). Lemma P claims  min over u of  (form + sum (k-k0) Om |u_k|^2) >= -mu.
import sys,os,io,contextlib,scipy.linalg as sla
nk=int(sys.argv[1]);rho=float(sys.argv[2]);lam=float(sys.argv[3]);Mt=int(sys.argv[4]);rmax=float(sys.argv[5]);sy=sys.argv
src=open('/tmp/tail/fields.py').read();src=src[:src.index("Nr=int(")];sys.argv=['x']
with contextlib.redirect_stdout(io.StringIO()): exec(src)
nu=.04;b=C.basis;rq=np.asarray(C.rq);wq=np.asarray(C.wq)
E=[np.asarray(b.eval(rq,d)) for d in range(3)]
eb=[np.asarray(b.eval(np.array([1.0]),d)) for d in range(2)]
ok=[j for j in range(E[0].shape[1]) if np.all(abs(E[0][rq>rmax,j])==0) and max(abs(eb[0][0,j]),abs(eb[1][0,j]))<1e-10]
sel=rq<=rmax;r=rq[sel];W=wq[sel]*r;E=[e[sel][:,ok] for e in E];n=len(ok)
P=[np.tensordot(c,np.asarray(b.eval(r,d)),axes=([2],[1])) for d in range(3)]
for d in range(3):
    for m_,g in gc.base_modes(r).items(): P[d][K,M+m_]+=g[d]
mm=np.arange(-M,M+1)[None,:,None];ri=1/r
U_r=1j*mm*P[0]*ri;U_t=-P[1];Z0=-(P[2]+P[1]*ri-mm**2*P[0]*ri**2)
w=(rho**np.arange(-K,K+1.))[:,None,None];U_r,U_t,Z0=U_r*w,U_t*w,Z0*w
ms=np.arange(-Mt,Mt+1);N1=len(ms)*n;print('dofs/harm',N1,'n',n,'r<',b and rmax,flush=True)
ur=[1j*m_*E[0]*ri[:,None] for m_ in ms];ut=-E[1];ze=[-(E[2]+E[1]*ri[:,None]-m_**2*E[0]*ri[:,None]**2) for m_ in ms]
Ma=np.zeros((nk*N1,)*2,complex);Q=np.zeros_like(Ma)
for a in range(nk):
  for i,m1 in enumerate(ms):
    si=slice(a*N1+i*n,a*N1+(i+1)*n);tr=(ur[i].conj()*W[:,None]).T;tt=(ut*W[:,None]).T
    G=tr@ur[i]+tt@ut;Ma[si,si]=G;Q[si,si]+=lam*nu*((ze[i]*W[:,None]).T@ze[i])+a*Om*G
    for a2 in range(nk):
      for j,m2 in enumerate(ms):
        l=a-a2;q=m1-m2
        if abs(q)>M or abs(l)>K: continue
        z0,Ur,Ut=Z0[K+l,M+q][:,None],U_r[K+l,M+q][:,None],U_t[K+l,M+q][:,None]
        Fr=-(z0*ut+ze[j]*Ut);Ft=z0*ur[j]+ze[j]*Ur          # zeta0 z x u + zeta z x U
        Q[si,slice(a2*N1+j*n,a2*N1+(j+1)*n)]+=(lam-1j)*(tr@Fr+tt@Ft)
Q=.5*(Q+Q.conj().T);Ma=.5*(Ma+Ma.conj().T);d=1/np.sqrt(np.diag(Ma).real);Q*=d[:,None]*d;Ma*=d[:,None]*d
Ma[np.diag_indices_from(Ma)]+=1e-12
e,v=sla.eigh(Q,Ma,subset_by_index=[0,2],overwrite_a=True,overwrite_b=True)
print('nk %d rho %.2f lam %.1f Mt %d rmax %.0f: TRUE min form %.4f -> true k0 threshold %.2f'%(nk,rho,lam,Mt,rmax,e[0],-e[0]/Om),flush=True)
