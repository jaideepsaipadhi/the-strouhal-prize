# 289 §1: absolute nonlocal-BS block c_nl (Route 1, right-preconditioned) + plain absolute cap. numpy float => IND.
# For the S->S block T'_k = E^nl_k D_k^{-1} (zero trace => u^B = 0, Lemma NL' exact):
#   u^nl = u^E, |du_E^(xi)| <= (1/2) eps_tot(xi) [ I-(x,xi)/|lam+|xi|| + I+(x,xi)/|lam-|xi|| ] * P(xi)     (Route 1)
#   |u^nl^(xi)| <= [ (1/2)(I- + I+) + |xi|/|lam^2-xi^2| ] * G * P(xi)                                   (plain cap)
#   I-(x,xi) = int_{R0}^x e^{-|xi|(x-x')} W(s)x/(W(s')x') dx',  I+ = int_x^inf (same)   [ball amplitude W^{-1}/(x sqrt nu)]
#   eps_tot(xi) = a_nd*G + 1 + nu xi^2 G  (from d_x phi = A phi + g, phi = D^{-1}g, ||phi|| <= G||g||; G = G_W(gam_k,0))
#   a_nd = |lam| eps/|c| + ||M||/|c| + 1/R0  (deficit multiplier incl. its energy-neutral imaginary part, M_k, d_x(1/x)).
# Block (S-norm, sup over x):  n'_k = sup_x ||M_k||(x) * <min(Route1, cap)>_P / <|xi|/(xi^2+|lam|^2)>_P   (assumption A_M: ||M|| scales
# with the y-sup of the local velocity; P = Gaussian profile e^{-xi^2 nu x} (odd k) or |xi|sqrt(nu x) e^{-xi^2 nu x} (even k): IND).
import numpy as np, os
nu=2/65; R=float(os.environ.get("R0","200")); Om=0.45660; eps=0.155; M1=1.625e-2; al=0.25
lam=lambda k:(1-np.sqrt(1+4j*nu*k*Om))/(2*nu)
g1=4.75e-3; gam=lambda k: g1 if k==1 else -lam(k).real
W=lambda x:(x/R)**al
def Gw(g):  # sup_s W(s) int_0^s e^{-g(s-t)} W(t)^{-1} dt  (grid)
    s=np.linspace(0,8/g+4e4,400001); x=R+s; ds=s[1]-s[0]; f=1/W(x); q=np.exp(-g*ds)
    from scipy.signal import lfilter
    gg=0.5*ds*(f+np.concatenate([[0],q*f[:-1]])); gg[0]=0; I=lfilter([1.0],[1.0,-q],gg); return float(np.max(W(x)*I))
xp=R*np.exp(np.linspace(0,np.log(2e3),6001))   # x' grid to 4e5
def Ipm(x,xi):
    f=W(x)*x/(W(xp)*xp); lo=xp<=x
    d=np.abs(x-xp); e=np.exp(-xi*d); em=np.where(lo,e,0.0); ep=np.where(~lo,e,0.0)
    dx=np.gradient(xp); Im=np.sum(em*f*dx); Ip=np.sum(ep*f*dx)
    Ip+= W(x)*x*4*xp[-1]**(-0.25)/W(xp[-1])*0  # tail beyond grid negligible for xi>=1e-4 (x^{-5/4} decay)
    return Im,Ip
XI=np.logspace(-4,1.5,700)
def block(k,Mscale):
    L=lam(k); c=abs(1-eps-2*nu*L); Mk=M1*abs(lam(1))/abs(L); and_=abs(L)*eps/c+Mk/c+1/R; G=Gw(gam(k))
    out=[]
    for x in R*np.exp(np.linspace(0,np.log(50),16)):
        P=np.exp(-XI**2*nu*x)*(1 if k%2 else XI*np.sqrt(nu*x))
        I=np.array([Ipm(x,z) for z in XI]); Im,Ip=I[:,0],I[:,1]
        r1=0.5*(and_*G+1+nu*XI**2*G)*(Im/abs(L+XI)+Ip/abs(L-XI))
        cap=G*(0.5*(Im+Ip)+XI/abs(L**2-XI**2))
        ref=XI/(XI**2+abs(L)**2)
        num=np.trapezoid(P*np.minimum(r1,cap),XI); den=np.trapezoid(P*ref,XI)
        Mx=Mk*((R/x)**0.5 if Mscale else 1.0)
        # absolute (no assumption A_M): y-sup of u via (1/2pi) int|u^|dxi (both signs of xi), Oseen-wake grad Omega (D=1.4557, IND)
        N=1.70 if k%2 else 1.21; prof=np.sqrt(4*np.pi*nu*x)/(x*np.sqrt(nu)*N)
        src=1.4557*1.70/(4*np.sqrt(np.pi)*nu*np.sqrt(x))
        nabs=src*2*np.trapezoid(P*np.minimum(r1,cap),XI)*prof/(2*np.pi)
        mloc=src*2*np.trapezoid(P*XI/np.abs(L**2-XI**2),XI)*prof/(2*np.pi)   # crude local M (to compare with 221's 1.625e-2)
        out.append((x,num/den,Mx*num/den,nabs,mloc))
    o=np.array(out); i=np.argmax(o[:,2]); j=np.argmax(o[:,3])
    return dict(k=k,a_nd=and_,G=G,ratio_at_max=o[i,1],x_at_max=o[i,0],n=o[i,2],nabs=o[j,3],xabs=o[j,0],mloc=o[0,4],nabs0=o[0,3])
if __name__=="__main__":
    print(f"R0={R} W=(x/R0)^{al}; M_1={M1}; eps={eps}")
    for Ms in (False,True):
        print("||M_k||(x) =", "M_k (R0/x)^1/2" if Ms else "M_k const (conservative)")
        for k in (1,2,3,4,6,10):
            d=block(k,Ms)
            print(f"  k={k}: a_nd={d['a_nd']:.4f} G_W={d['G']:.1f}  avg ratio(min route1,cap)={d['ratio_at_max']:.3g} at x={d['x_at_max']:.0f}"
                  f"  n'_k(A_M)={d['n']:.3g} | ABS n'_k={d['nabs']:.3g} (x={d['xabs']:.0f}; at R0 {d['nabs0']:.3g}); crude local M at R0={d['mloc']:.3g}")
    # what a_nd would make n'_1 = 0.5 (diagnostic: how much of the deficit phase would have to be conjugated away)
