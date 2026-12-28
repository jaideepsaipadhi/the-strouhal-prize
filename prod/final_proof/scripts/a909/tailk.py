"""909, Lemma K: the harmonics |k| > KM.  At every point the form on (z_a, z_b), a: the harmonics KM-L < |k| <= KM next to the cut, b: |k| > KM, is at least  - p1 |grad z_a|^2 - p2 |z_a|^2,
 provided  d_k >= 0 for all k > KM.  Everything enters through maxima over time of |U|, |S|, |grad U| and of their oscillating parts.   Main: smallest admissible KM by radius."""
import numpy as np
from form import base,Om,KB,ETA,C0,CH,GS,GX,GL,GW,nu
G=nu*(1-ETA);T1,T2=.9,.1
gam=lambda k:np.minimum(GS*k,GX)*np.clip((k-GL)/GW,0,1)
def maxima(b,ph):
    """b: base fields (7, KB+1, n), ph: time functions -> |U|,|S|,|grad U| (maxima over time) and |U_l|,|S_l|,|grad U_l| (complex amplitudes, l = 1..KB)"""
    f=np.einsum('ikn,kt->int',b[:5],ph,optimize=True).real;S=np.sqrt(f[3]**2+.25*(f[4]-f[2])**2);a=abs(b[:5,1:])**2;return np.hypot(f[0],f[1]).max(1),S.max(1),(S+.5*abs(f[2]+f[4])).max(1),np.sqrt(a[0]+a[1]),np.sqrt(2*a[3]+.5*abs(b[4,1:]-b[2,1:])**2),np.sqrt(2*a[3]+a[2]+a[4])
ALS=[(.18,.18,.08),(.12,.1,.05),(.07,.05,.03),(.04,.02,.02),(.02,.01,.01)]                          # weights in Young's inequality ; the best set is taken (small oscillating parts: small weights)
def tail(M,KM,r,dG=0.,dz=0.):
    """ -> p1 (KB, n): price per |grad z_a|^2, p2 (KB, n): price per |z_a|^2, for the harmonics KM-l < |k| <= KM ;  min over k > KM of d_k / (gam_k k Om) ; dG, dz: parts of the coefficients of |grad z|^2 and |z|^2 that are reserved for errors"""
    G=nu*(1-ETA)-dG;U,S,D,Ul,Sl,Dl=M;kk=np.arange(KM+1.);gM=gam(kk[-1])*KM*Om;ga=gam(kk).max();k=np.arange(KM+1,max(KM+2,int(GX/GS)+3),dtype=float)[:,None];g=gam(k);rh=float(g[0,0]);fr=(Ul+1e-9)/(Ul+1e-9).sum(0);A=2*Sl+Dl*ga;f3=(A+1e-9)/(A+1e-9).sum(0);best=None
    for AL1,AL2,AL3 in ALS:
        p1=AL1*G*fr;t=AL2*fr;p3=AL3*gM*f3
        d=(1-CH)*g*k*Om-C0-dz-S-.5*D*rh-(A**2/(2*p3)).sum(0)-g*g*(U**2/(4*(1-AL2)*G)+(Ul**2/(4*p1)).sum(0)+D/(2*rh)+(Dl**2/(2*p3)).sum(0));o=p1,p3+Ul**2*ga**2/(4*t*G),(d/(g*k*Om)).min(0)          # beyond the last k tested gam is constant and d_k increases with k
        if best is None or o[2].min()>best[2].min()+.01: best=o
    return best
if __name__=='__main__':
    ph=np.exp(1j*np.outer(np.arange(KB+1),2*np.pi*np.arange(64)/64))*np.r_[1.,2*np.ones(KB)][:,None]
    for R in (1.001,1.05,1.1,1.2,1.3,1.4,1.5,1.7,1.9,2.1,2.3,2.8,3.4,4,5,6,8,10,13,14,17,22,30,47,70,100,150,200,400,1000):
        th=np.r_[np.linspace(0,min(1.2,14/R),60),np.linspace(min(1.2,14/R),np.pi,60)];M=maxima(base([R],th)[:,:,0],ph);km=next((K for K in range(3,90) if tail(M,K,R)[2].min()>.05),99);p=tail(M,km,R);print('r=%7.2f  |U| %.2f |S| %.3f |grad U| %.3f  |U_1| %.1e |U_2| %.1e : KM >= %d   sum p1/G %.2f  sum p2/(gam k Om) %.2f  min d %.2f'%(R,*[v.max() for v in M[:3]],M[3][0].max(),M[3][1].max(),km,p[0].sum(0).max()/G,p[1].sum(0).max()/(gam(np.array(float(km)))*km*Om),p[2].min()))
