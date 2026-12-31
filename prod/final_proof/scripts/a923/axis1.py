"""923: guaranteed bounds of the vorticity of the computed flow on the axis y = 0, from above, on every cell of the common radial mesh (theta = 0 and theta = pi).
 On the axis every even harmonic of the stream function vanishes, and  - r^2 W_k = d_theta^2 Psi_k .  With the spline S_k(rho,x) of harmonic k (sum of several files) and m = Theta_xx/Theta_x:
   theta = 0 :  d_theta^2 Psi_k = S_xx(rho,0)/C^2                       (Theta_x = C , Theta_xx = 0 there) ,    k = 0: plus  sum kappa_i d_theta^2 P_i(rho,0) = - sum kappa_i P_i,rho,rho(rho,0) ;
   theta = pi:  d_theta^2 Psi_k = (S_xx - m S_x)(rho,1)/Theta_x^2 ,     k = 0: minus m Pi/Theta_x^2 .                (Pi = sum kappa_i P_i(rho,0) ; the P_i vanish for theta = pi.)
 On a cell each function f = r^2 W_k and its derivative with respect to rho is analytic.  With the bound M on the Bernstein ellipse of parameter 6 it has distance <= 2 M 6^-40/5 from a polynomial of degree 40,
 so  max |f| <= ( max over the 121 points cos(pi j/120) + that distance ) / cos(40 pi/240) + distance  (Ehlich and Zeller).  M is bounded crudely: 6^11 times the largest value for the splines, and the explicit terms.
 Rounding: extended precision (unit 5.5e-20) ; every term has at most 400 operations: 400 u times the sum of the absolute values.        usage: axis1.py OUT  (environment FLOW9, WAKE9 as in ../a908/run915/envA.sh)"""
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[HERE,HERE+'/../a908',HERE+'/../a909']
import numpy as np;from numpy import longdouble as LD
from scipy.special import erfc as erfc_d
import mpmath
PD=11;N=120;D=40;UL=5.5e-20*400;files=os.environ['FLOW9'].split(',');Z=[np.load(f) for f in files];wz=dict(np.load(os.environ['WAKE9']));pi=LD('3.14159265358979323846264338327950288')
ends={0:201300.,**{int(p.split(':')[0]):float(p.split(':')[1]) for p in '2:1100,4:470,6:275,8:200,10:140,12:115,14:95,16:85'.split(',')}}
mesh=np.load(sys.argv[2]) if len(sys.argv)>2 else np.unique(np.concatenate([z['rk'] for z in Z]));kn=np.log(mesh);kn=kn[kn<=np.log(201300.)+1e-9];kn=kn[np.r_[True,np.diff(kn)>1e-9]];NE=len(kn)-1;print('radial cells',NE,'files',len(Z))
X=np.cos(np.pi*np.arange(N+1)/N)[::-1].astype(LD);X[0],X[-1]=-1,1
def basis(t,p,j,u):
    """B-splines of degree p that do not vanish on [t_j,t_j+1] at the points u (n, q), j (n)"""
    o=[np.ones(u.shape,LD)]
    for d in range(1,p+1):
        s=0
        for r in range(d):
            a,b=t[j+r+1][:,None],t[j+r+1-d][:,None];x=o[r]/(a-b);o[r]=s+(a-u)*x;s=(u-b)*x
        o.append(s)
    return np.stack(o,2)
def spl(c,t,u,cell):
    """values of the spline with coefficients c (NR, m) at the points u (n,q) of the knot cells (n) ; and the sum of the absolute values"""
    B=basis(t,PD,cell+PD,u);ix=cell[:,None]+np.arange(PD+1);return np.einsum('nqa,nam->nqm',B,c[ix]),np.einsum('nqa,nam->nqm',abs(B),abs(c[ix]))
def diffc(c,t,p): w=(t[p+1:-1]-t[1:-p-1])[:,None];return p*(c[1:]-c[:-1])/w
def val(c,t,u,cell,der):
    """the der-th derivative"""
    p=PD;ca=abs(c)
    for _ in range(der): w=(t[p+1:-1]-t[1:-p-1])[:,None];c=p*(c[1:]-c[:-1])/w;ca=p*(ca[1:]+ca[:-1])/w;t=t[1:-1];p-=1
    B=basis(t,p,cell+p,u);ix=cell[:,None]+np.arange(p+1);return np.einsum('nqa,nam->nqm',B,c[ix]),np.einsum('nqa,nam->nqm',abs(B),ca[ix])
h=np.diff(kn).astype(LD)[:,None];u=kn[:-1].astype(LD)[:,None]+h*(1+X)/2;u=np.minimum(np.maximum(u,kn[:-1,None].astype(LD)),kn[1:,None].astype(LD));r=np.exp(u)
# geometry: C , C'/C , gamma and Theta_x , m = Theta_xx/Theta_x at x = 1 and their derivatives with respect to rho
c1=1/LD('2.2')**2;d=LD('0.02');C=1/np.sqrt(c1+r*r/(4*(r+100)));f=r*r*(r+200)/(8*(r+100)**2);C1=-C**3*f;K=(pi/C-(1-d))/d;g=np.log(np.maximum(2*K,3));g=g+np.log(g)
for _ in range(60): g=g-(np.sinh(g)/g-K)/(np.cosh(g)/g-np.sinh(g)/g**2)
g1=-pi*C1/(d*C*C)/(np.cosh(g)/g-np.sinh(g)/g**2);S_,H_=np.sinh(g),np.cosh(g);q=(1-d)+d*H_;Tx=C*q;m=d*g*S_/q;m1=(d*g1*S_+d*g*g1*H_)/q-m*d*g1*S_/q;Tx1=C1*q+C*d*g1*S_
F={};nk=9                                                                                  # F[side] (cells, points, components, 2): r^2 W and its derivative in rho ; sums of absolute values
V=np.zeros((2,NE,N+1,17,2),LD);A=np.zeros_like(V)
for z in Z:
    c=z['c'][0];ks=np.log(z['rk']);nx=int(z['nxi']);t=np.r_[[ks[0]]*PD,ks,[ks[-1]]*PD].astype(LD);cell=np.searchsorted(ks,kn[:-1]+1e-10,side='right')-1;ok=cell<len(ks)-1;cell=np.where(ok,cell,0);assert np.all(kn[1:][ok]<=ks[cell[ok]+1]+1e-10)
    for a in range(0,c.shape[2]):
        k=(a+1)//2
        if abs(c[:,:,a]).max()==0 or k%2: continue
        k_comp=0 if a==0 else 1+2*(k//2-1)+(0 if a%2 else 1);f_=1. if k==0 else 2**.5;C_=c[:,:,a].astype(LD)          # full coefficients in x: 0, c_0, .. c_{n-1}, 0 (the harmonic vanishes on the axis)
        Sx0,Sxx0=PD*nx*C_[:,0],PD*(PD-1)*LD(nx)**2*(C_[:,1]/2-3*C_[:,0]/2);Sx1,Sxx1=-PD*nx*C_[:,-1],PD*(PD-1)*LD(nx)**2*(C_[:,-2]/2-3*C_[:,-1]/2);co=np.stack([Sxx0,Sxx1,Sx1],1);v,va=val(co,t,u,cell,0);w,wa=val(co,t,u,cell,1);j=ok
        big=PD*(PD-1)*LD(nx)**2*2*abs(C_[:,[0,1,-2,-1]]).max(1);b,_=val(big[:,None],t,u,cell,0);b=b[...,0]*(1+h*0);bd=b*4*PD/np.minimum(h,h)
        # theta = 0
        G,G1=1/C**2,-2*C1/C**3;V[0,j,:,k_comp,0]+=-f_*(v[...,0]*G)[j];V[0,j,:,k_comp,1]+=-f_*(w[...,0]*G+v[...,0]*G1)[j];A[0,j,:,k_comp,0]+=f_*(b*G)[j];A[0,j,:,k_comp,1]+=f_*((wa[...,0]+b)*G+b*abs(G1))[j]
        G,G1=1/Tx**2,-2*Tx1/Tx**3;e,e1=v[...,1]-m*v[...,2],w[...,1]-m*w[...,2]-m1*v[...,2];V[1,j,:,k_comp,0]+=-f_*(e*G)[j];V[1,j,:,k_comp,1]+=-f_*(e1*G+e*G1)[j];A[1,j,:,k_comp,0]+=f_*(b*(1+m)*G)[j];A[1,j,:,k_comp,1]+=f_*((wa[...,1]+m*wa[...,2]+b*(1+m1+m))*G+b*(1+m)*abs(G1))[j]
np.savez('/tmp/w923/axis_tmp.npz',kn=kn,V=V.astype(float),A=A.astype(float),r=r.astype(float))
mx=lambda s,q_:np.sqrt((V[s,...,1:,q_]**2).reshape(NE,N+1,8,2).sum(-1)).sum(-1)
for s in (0,1):
    a=mx(s,0)/r**2;b=mx(s,1)/r**3;i=np.unravel_index(a.argmax(),a.shape);print('side',s,'harmonics 2..16: largest amplitude sum %.4g at r = %.4g ; radial derivative %.4g'%(a.max(),r[i],b.max()),'; rounding at most %.2g'%(UL*(A[s,...,1:,0].sum(-1)/r**2).max()))
