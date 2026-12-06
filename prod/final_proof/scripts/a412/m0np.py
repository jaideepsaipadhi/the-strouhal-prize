# 787: numpy replacement for cpladj.m0run_jit (identical math; the JAX version spent ~32 s/period, 29 s of it in vmap(forcing_j))
import numpy as np, scipy.sparse as sp
import m0lib as M0L
def build(A):
  B0,B1,B2=[np.asarray(b) for b in A.M.Bd]; rij=np.asarray(A.rij); NM=A.NM; mp=np.arange(NM)
  zb=np.asarray(M0L.zb); ub=np.asarray(M0L.ubr); ks=np.asarray(M0L.ksB); mvB=list(M0L.mvB)
  sel=[(j,m) for j,m in enumerate(mvB) if m!=0 and abs(m)<NM]; J=np.array([j for j,_ in sel]); MM=np.array([-m for _,m in sel]); aM=np.abs(MM); pos=MM>0
  zbJ=zb[:,J].reshape(len(ks),-1); ubJ=ub[:,J].reshape(len(ks),-1); nq=zb.shape[2]
  rM=np.asarray(A.rM); rsM=np.asarray(A.rsM); oM=np.asarray(A.oM)
  Aex=sp.csr_matrix(np.where(abs(np.asarray(A.Aexj))>0,np.asarray(A.Aexj),0)); LU=sp.csr_matrix(np.where(abs(np.asarray(A.LUj))>1e-300,np.asarray(A.LUj),0))
  Pf=np.asarray(A.M.Pfit[A.PIV[0]]); Wm=np.asarray(A.M.W); rq=np.asarray(A.rq); M=A.M; NST=A.NST; NT=A.NT; RO=A.RO; PIV0=A.PIV[0]
  def forcings(Ys):   # Ys (K, nb, NM) complex, times n*H
    K=len(Ys); Yf=np.moveaxis(Ys,0,1).reshape(B0.shape[1],-1)
    P0=(B0@Yf).reshape(-1,K,NM); P1=(B1@Yf).reshape(-1,K,NM); P2=(B2@Yf).reshape(-1,K,NM)
    w=-(P2+P1*rij[:,None,None]-(mp**2)*P0*(rij**2)[:,None,None]); ur=1j*mp*P0*rij[:,None,None]
    E=np.exp(1j*np.outer(np.arange(K)*M.H,ks*M0L.OmB))           # (K, nk)
    Ob=(E@zbJ).reshape(K,len(J),nq); Ub=(E@ubJ).reshape(K,len(J),nq)
    pu=ur[:,:,aM]; pw=w[:,:,aM]; pu=np.where(pos,pu,np.conj(pu)); pw=np.where(pos,pw,np.conj(pw))   # (nq,K,J)
    F=np.einsum('kjq,qkj->kq',Ob,pu)+np.einsum('kjq,qkj->kq',Ub,pw)
    return np.array([np.interp(rM,rsM,np.real(F[k])[oM]) for k in range(K)])
  def m0run(Y0,states,GK):
    uR=GK/(2*np.pi*RO); u=np.interp(rM,rsM,np.real(-(B1@Y0)[oM,0])); u[0]=0; u[-1]=uR[0]
    Fs=forcings(np.concatenate([Y0[None],states],0)); out=[Y0[PIV0,0]]
    for n in range(NST):
      Fp,Fn=Fs[n],Fs[n+1]
      for k in range(M.sub):
        a=(k+0.5)/M.sub; rhs=Aex@u-M.dt*((1-a)*Fp+a*Fn); rhs[0]=0; rhs[-1]=(1-(k+1)/M.sub)*uR[n]+((k+1)/M.sub)*uR[n+1]; u=LU@rhs
      out.append(Pf@(np.interp(rq,rM,u)*Wm))
    A0=np.array(out,dtype=complex); return A0.real,A0.imag
  return m0run,forcings
