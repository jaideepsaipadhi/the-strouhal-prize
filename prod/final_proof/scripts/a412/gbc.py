# 568: table a_n for the affine m=0 condition at RO_small, taken from a big-disc run's u_theta(RO_small, t) (exact one-way nesting test)
import sys,numpy as np
big,dump,small,ROs,out=sys.argv[1],sys.argv[2],sys.argv[3],float(sys.argv[4]),sys.argv[5]
def hdr(f):
  h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; d=np.memmap(f,np.float64,'r'); o=10+3+M+3*M*M+ND; rq=1/np.array(d[o:o+nq]); o+=nq
  return h,rq,np.array(d[o:o+nq*nb]).reshape(nq,nb)
h,rq,B0=hdr(big); nb,NM,NST=h[0],h[2]+1,h[7]
# psi_r at ROs: exact poly fit on the element ending at ROs
oo=np.argsort(rq); el=oo.reshape(-1,16); k=[i for i in range(len(el)) if rq[el[i]].max()<ROs and (i+1==len(el) or rq[el[i+1]].min()>ROs)][0]; x=rq[el[k]]; a,b=x.min(),x.max()
c=(a+b)/2; hw=(b-a)/2+1e-9; V=np.polynomial.legendre.legvander((x-c)/hw,15)
d1=np.array([np.polynomial.legendre.Legendre(np.linalg.solve(V,B0[el[k],j])).deriv()((ROs-c)/hw)/hw for j in range(nb)])
D=np.fromfile(dump).reshape(NST,2,nb,NM)[:,:,:,0]; pr=(D[:,0]+1j*D[:,1])@d1; pr=np.r_[0,pr]
_,_,B0s=hdr(small); piv=np.fromfile(sys.argv[6],np.int64,NM)[0]
# v1 of the small disc's pivot (slope) dof at ROs
hs,rqs,_=hdr(small); oo=np.argsort(rqs); last=oo[-16:]; x=rqs[last]; a,b=x.min(),x.max(); c=(a+b)/2; hw=(b-a)/2+1e-9; V=np.polynomial.legendre.legvander((x-c)/hw,15)
v1p=np.polynomial.legendre.Legendre(np.linalg.solve(V,B0s[last,piv])).deriv()((ROs-c)/hw)/hw
A=pr/v1p; print('Gamma(%g) at end = %.4f ; max|a| %.3e'%(ROs,2*np.pi*ROs*np.real(-pr[-1]),abs(A).max()))
with open(out,'wb') as fh: np.array([len(A)],np.int64).tofile(fh); np.c_[A.real,A.imag].ravel().tofile(fh)
