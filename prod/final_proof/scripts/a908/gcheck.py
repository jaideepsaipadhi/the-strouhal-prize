"""908: condition (A) on the whole exterior with the chosen functionals: disc modes (21, lam<0.3) and outer modes.  Q' - eta V + sum beta_i e_i e_i^T must have no negative direction.
 n_-(A + E b E^T) = n_-(A) + n_-(-b^-1 - E^T A^-1 E) - n.     usage: gcheck.py KH nxi hs eta store OUTTAG FAC   (beta_i = FAC (eta - lam_i) + ADD)     env as gform"""
import sys
from gform import *
import gform
from modeom import Disc,Out
OT,FAC,ADD=sys.argv[6],float(sys.argv[7]),float(sys.argv[8]);Ds=Disc();Ou=Out(OT);n=Ds.n+Ou.n;r=G.r[:,0];geo=(G.tx_,G.txx_,G.tr_,G.trx_,G.trr_);E=np.zeros((n,G.NR,nx,H));be=np.maximum(np.r_[eta-Ds.lam,eta-Ou.lam],0)*FAC+ADD
for i in range(n):
    for k in range(KH+1):
        w=Ds.om(i,k,r,G.th) if i<Ds.n else Ou.om(i-Ds.n,k,r,geo,G.xi)
        if not abs(w).max(): continue
        g=G.adj(k,0*w,0*w,2*nu*w*G.dA)                           # both half planes
        if k==0: E[i,:,:,0]=g.real
        else: E[i,:,:,2*k-1]=2**.5*g.real;E[i,:,:,2*k]=-2**.5*g.imag
E[:,:2]=0;E[:,-2:]=0;log('functionals: %d disc, %d outer'%(Ds.n,Ou.n))
neg,mn,pos,fac,tt=eliminate(True);AE=np.array([solve(fac,e) for e in E]);Cm=np.einsum('iab,jab->ij',E.reshape(n,G.NR,nb),AE.reshape(n,G.NR,nb),optimize=True);Cm=.5*(Cm+Cm.T);
for fa,ad in ((1.,0.02),(1.2,.1),(1.5,.2),(2.,.5),(4.,2.)):
    b_=np.maximum(np.r_[eta-Ds.lam,eta-Ou.lam],0)*fa+ad;S_=-np.diag(1/b_)-Cm;ev=np.linalg.eigvalsh(S_*np.sqrt(np.outer(b_,b_)));log('beta = %.1f (eta-lam) + %.2f : n_-(form) = %d ; n_-(form + %d functionals) = %d   (scaled capacitance eigenvalues nearest zero: %s)'%(fa,ad,neg.sum(),n,neg.sum()+(ev<0).sum()-n,np.sort(abs(ev))[:3].round(3)))
np.savez('/tmp/w908/gcheck.npz',Cm=Cm,be=be,neg=neg)
