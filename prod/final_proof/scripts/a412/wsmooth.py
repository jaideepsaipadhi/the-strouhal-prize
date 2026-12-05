# 760: spectral (barycentric Chebyshev-Lobatto) evaluation of W on its own element structure:
# 13 x-elements, 21 CL nodes in log x each; 41 CL nodes in eta = y/sqrt(nu x) on [-8,8].
import numpy as np
Z=np.load('/home/claude/the-strouhal-prize/prod/final_proof/data/session_1127/W48_1/w.npz',allow_pickle=True)
NX,NE_=21,41; xf=Z['xf'].reshape(273,41)[:,0]; eta=Z['eta']; nu=0.04
def bw(n): w=np.ones(n); w[0]=w[-1]=0.5; return w*(-1.0)**np.arange(n)
WX,WE=bw(NX),bw(NE_)
def bary(nodes,w,x):   # matrix (len(x), len(nodes))
  d=x[:,None]-nodes[None,:]; ex=np.isclose(d,0,atol=1e-13); d[ex]=1; M=w[None,:]/d; M/=M.sum(1,keepdims=True)
  r=ex.any(1); M[r]=ex[r].astype(float); return M
def evaluator(X,Y):
  x=X.ravel(); e=Y.ravel()/np.sqrt(nu*x); inside=abs(e)<=8
  Me=bary(eta,WE,np.clip(e,-8,8)); Me[~inside]=0
  el=np.clip(np.searchsorted(xf[::21][1:],x,side='right'),0,12)
  def ev(key):
    F=Z[key].reshape(273,41); out=np.zeros(x.shape,dtype=complex if np.iscomplexobj(F) else float)
    for j in np.unique(el):
      s=el==j; nodes=np.log(xf[21*j:21*j+21]); Mx=bary(nodes,WX,np.log(x[s]))
      out[s]=((Mx@F[21*j:21*j+21])*Me[s]).sum(1)
    return out.reshape(X.shape)
  return ev
