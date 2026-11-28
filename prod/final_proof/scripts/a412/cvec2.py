# 566: elimination vectors from the export itself: basis value/derivative at RO by exact polynomial fit on the last element's 16 Gauss points
import sys,numpy as np
f=sys.argv[1]; RO=float(sys.argv[2]); out=sys.argv[3]
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=10+3+M+3*M*M+ND; rq=1/np.array(d[o:o+nq]); o+=nq
B0=np.array(d[o:o+nq*nb]).reshape(nq,nb); B1=np.array(d[o+nq*nb:o+2*nq*nb]).reshape(nq,nb)
oo=np.argsort(rq); last=oo[-16:]; x=rq[last]; a,b=x.min(),x.max(); print('last element quad span',a,b)
V=np.polynomial.legendre.legvander((x-(a+b)/2)/((b-a)/2+1e-9) ,15)
def endval(F,deriv):
  c=np.linalg.solve(V,F); L=np.polynomial.legendre.Legendre(c); s=(RO-(a+b)/2)/((b-a)/2+1e-9)
  return (L.deriv() if deriv else L)(s)/(((b-a)/2+1e-9) if deriv else 1)
v0=np.array([endval(B0[last,j],0) for j in range(nb)]); v1=np.array([endval(B0[last,j],1) for j in range(nb)])
# check derivative consistency against exported B1 at quad pts
print('B1 fit check', max(abs(np.array([np.polynomial.legendre.Legendre(np.linalg.solve(V,B0[last,j])).deriv()((x-(a+b)/2)/((b-a)/2+1e-9))/((b-a)/2+1e-9) for j in range(nb)]).T-B1[last]).max(),1e-300))
ip=int(np.argmax(abs(v0))); print('ip',ip,'v0 nz',np.nonzero(abs(v0)>1e-9)[0],'v1 nz',np.nonzero(abs(v1)>1e-9)[0],'v1',v1[abs(v1)>1e-9])
cid=np.array(d[10+3+M+3*M*M+ND+nq+5*nq*nb+NM*0: 10+3+M+3*M*M+ND+nq+5*nq*nb+NM*0+NM].view(np.int64)) if False else None
def endd2(F):
  c=np.linalg.solve(V,F); L=np.polynomial.legendre.Legendre(c); s=(RO-(a+b)/2)/((b-a)/2+1e-9); return L.deriv(2)(s)/((b-a)/2+1e-9)**2
v0[abs(v0)<1e-9]=0; v1[abs(v1)<1e-9]=0; v2=np.array([endd2(B0[last,j]) for j in range(nb)]); v2[abs(v2)<1e-7]=0
mode=sys.argv[4] if len(sys.argv)>4 else 'dtn'
piv=np.zeros(NM,np.int64); S=np.zeros((NM,nb)); LR=np.zeros((NM,nb))
for m in range(NM):
  LR[m]=v2+v1/RO-m*m*v0/RO**2            # Lap_m at RO (export added m v0 LR^T to A; integ8c CVEC removes it)
  if m==0:
    if mode in ('dtn','circ'): p=int(np.argmax(abs(v1))); c=v1            # u_theta(RO)=0
    else: p=ip; c=v0                                            # old: psi(RO)=0 only (gauge), circulation free
  else:
    p=ip; c=v1+m/RO*v0 if mode in ('dtn','dtn1') else v0      # mode 'circ': m=0 Kelvin, m>=1 old wall         # DtN  vs old wall psi(RO)=0
  sv=-c/c[p]; sv[p]=0; piv[m]=p; S[m]=sv
with open(out,'wb') as fh: piv.tofile(fh); S.tofile(fh); LR.tofile(fh); np.array([v0[ip]]).tofile(fh)
print('mode',mode,'pivots m0,m1',piv[0],piv[1],'s1 nz',np.nonzero(S[1])[0],S[1][S[1]!=0])
