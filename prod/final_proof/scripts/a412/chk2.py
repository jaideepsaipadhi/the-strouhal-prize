import numpy as np,sys
sys.argv=['x','/tmp/c48P.bin','48','0','/tmp/cv48circ.bin','/tmp/q.bin']
exec(open('couple_circ.py').read().split("V1P=float")[0])
z0=sum(2*np.real(1j*k*S.Om*S.wb[k]) for k in range(1,len(S.wb)))
P0,P1,w=profiles(Y0); m=np.arange(1,6)
# psi_r at R via fit on last element (P1 at quad near R is fine approx) use exact endpoint fit
oo=np.argsort(rq); last=oo[-16:]; x=rq[last]; a,b=x.min(),x.max(); c=(a+b)/2; hw=(b-a)/2+1e-9; V=np.polynomial.legendre.legvander((x-c)/hw,15)
def endv(F,dd): L=np.polynomial.legendre.Legendre(np.linalg.solve(V,F)); return (L.deriv(dd) if dd else L)((RO-c)/hw)/hw**dd
pR=np.array([endv(P0[last,mm],0) for mm in m]); prR=np.array([endv(P0[last,mm],1) for mm in m])
print('row A actual  R psi_r + m psi :',np.round(RO*prR+m*pR,5))
pi=psi_ind(z0)[1:6]; print('2 m psi_ind (strip)            :',np.round(2*m*pi,5))
print('psi(R)',np.round(pR,5),' R psi_r',np.round(RO*prR,5))
