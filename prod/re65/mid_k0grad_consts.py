# mid_k0grad_: closed-form constants + seconds-long sanity checks (float, NOT interval)
import numpy as np, mpmath as mp
from scipy.special import k0e, k1e
a=12.5; nu=1/25; b=a/4; CPhi=4.573*a/np.pi
def M2(z0):  # hand constant for |D2 Phi| <= (a^1.5/pi) M e^{-ad/2}|z|^{-3/2}, |z|>=z0/a
    s=np.sqrt
    return (s(np.pi/2)*(16/(np.e**2*z0)+4/np.e+s(2/z0)*(3/np.e)**1.5)
            + s(np.pi/8)*(2+s(2/(np.e*z0))) + (s(np.pi/2)+z0**-0.5)*(2+2*s(2/(np.e*z0))))
def It_hand(T): return np.sqrt(T)*(2*np.sqrt(2)+4-2*np.log(T)+2*T/3)
def It_quad(T): return float(mp.quad(lambda t: t**-0.5*mp.exp(t)*mp.besselk(0,t),[0,T]))
cz_m=6/(1-np.sqrt(3)/2)
def supf(c,k): s=np.linspace(0,20,200001); return ((1+c*s)*np.exp(-k*s)).max()
for R in [200.,50.,1.]:
    z0=a*R/2; C2=a**1.5*M2(z0)/np.pi; T=b/6+b/(3*R)
    Mp=supf(6,b); rr=np.linspace(R,R+400,40001); Mm=((1+2*rr)*np.exp(-a*(1-np.sqrt(3)/2)/3*rr/4)).max()
    Mz=max(Mp,Mm)
    sec=(16*np.pi/3)*1.5**1.5*np.sqrt(np.pi/(16*b))
    kNp=Mp*2*np.sqrt(2)*np.sqrt(3/b)*It_hand(T)+sec; kNm=Mm*2*np.sqrt(2)*np.sqrt(3/b)*It_hand(T)
    kN=max(kNp,kNm); JN=C2*2*np.sqrt(2)*(1+1/R)*kN
    KB=4*np.pi*CPhi; KF=CPhi*2*np.pi*np.sqrt(np.pi/(2*b))*(8+4/R)
    lam=np.sqrt(5)/(2*np.pi)+np.sqrt(5)*nu*CPhi
    P1=np.pi**3*(1+1/R)+16*np.sqrt(2)*np.pi*(2+1/R)
    P2i=np.sqrt(a/np.pi)*1.5*np.pi**2*2**0.75*np.sqrt(1+1/R)
    P2o=4*np.pi/np.sqrt(1+R/2)+4*np.sqrt(2)*np.pi*np.sqrt(1+R)/R
    Cpsi=lam*P1+P2i+P2o
    print(f"R={R:g}: M2={M2(z0):.4f} C2={C2:.2f} T={T:.4f} It_hand={It_hand(T):.4f} It_quad={It_quad(T):.4f}")
    print(f"   M+={Mp:.4f} M-={Mm:.3e} kN={kN:.3f}  J_N/G={JN:.1f}  bdry/G={KB:.2f}  F-part/F={KF:.2f}")
    print(f"   => sup W^2|grad om| <= {KF:.1f} F + {KB+JN:.1f} G ;  lam={lam:.4f} P1={P1:.2f} P2in={P2i:.2f} P2out={P2o:.3f} Cpsi={Cpsi:.2f}")
# sanity: true sup of ||D2Phi||_op |z|^{3/2} e^{ad/2} over |z|>=r0, vs C2
def H(z1,z2):
    r=np.hypot(z1,z2); c=z1/r; s=z2/r; zt=a*r; d=r-z1
    K0=k0e(zt); K1=k1e(zt); e=np.exp(-a*d)*a**3/np.pi
    h11=e*(K0-2*c*K1+c*c*K0+K1/zt*(2*c*c-1)); h12=e*(-s*K1+c*s*K0+2*c*s*K1/zt); h22=e*(s*s*K0+K1/zt*(2*s*s-1))
    tr=h11+h22; det=h11*h22-h12**2; op=np.abs(tr)/2+np.sqrt((h11-h22)**2/4+h12**2)
    return op*r**1.5*np.exp(a*d/2)
for r0 in [0.5,100.]:
    rr=np.geomspace(r0,1e5,400)[:,None]; th=np.linspace(1e-4,np.pi,2001)[None,:]
    v=H(rr*np.cos(th),rr*np.sin(th)); print("r0",r0,"true sup",v.max(),"bound C2",a**1.5*M2(a*r0)/np.pi)
# check trace identity H11+H22 = 2a dPhi/dz1 by finite differences of Phi
Phi=lambda z1,z2:(a/np.pi)*np.exp(a*z1-a*np.hypot(z1,z2))*k0e(a*np.hypot(z1,z2))
z1,z2,h=3.0,0.7,1e-4
fd11=(Phi(z1+h,z2)-2*Phi(z1,z2)+Phi(z1-h,z2))/h**2; fd12=(Phi(z1+h,z2+h)-Phi(z1+h,z2-h)-Phi(z1-h,z2+h)+Phi(z1-h,z2-h))/(4*h*h)
r=np.hypot(z1,z2);c=z1/r;s=z2/r;zt=a*r;K0=k0e(zt);K1=k1e(zt);e=np.exp(-a*(r-z1))*a**3/np.pi
print("H11 fd vs formula",fd11,e*(K0-2*c*K1+c*c*K0+K1/zt*(2*c*c-1)),"H12",fd12,e*(-s*K1+c*s*K0+2*c*s*K1/zt))
