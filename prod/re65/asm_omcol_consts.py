# asm_omcol_: closed-form evaluation of the M-part (psi-DtN row) of the Om-column bound, ASM_OMCOL.md. <1 s.
# Entry_k <= |k|*(mt*t_k + mL*Lbar_k), t_k=sup What^3|omb_k(R)|, Lbar_k=sup|Lambda_k omb_k| (=|d_r omb_k(R)| up to the Y4 residual).
import math
nu=0.04; T=2**1.5; x=math.log(T)/2; Om=0.44   # Om lower bound on the ball (Omb~0.4508, ASM_NORM)
for R in (100,200):
    b=x/R; tau=1/(b*(1-2*nu*b)); mu=1/nu
    for _ in range(50):
        d=nu/R+(2/mu+4*nu)/tau; mu=(1+d)/nu
    c=(1+R)**-1.5            # c per unit t ; |omega|<=c*t*E ; V1=(|k|c/2) m (p+tau) E
    G=math.pi**1.5/math.sqrt(2*b)   # angular Gaussian factor times sqrt(rho)
    # per unit |k| t:
    Lam1=c/2*mu*(2*R+tau)                                   # sup|d_r w1| (Kato+B)
    A3=c/2*((4*R+tau)*math.pi/R + G*(2*(2/3)*(2*R)**-1.5 + tau*(2/5)*(2*R)**-2.5))
    B3=c*(math.pi/R + G*(2/5)*(2*R)**-2.5)                   # per unit t (no k)
    rem=(R**2/math.pi)*(c/2*mu*(4*R+tau)*2*math.pi*math.log(2) + c*G*(4*(2*R)**-0.5 + tau*(2/3)*(2*R)**-1.5))
    # boundary functionals: omega part split into t-part and Lbar-part
    def bt(n): return 2*math.pi*R*(c*R**-n + nu*c*n*R**(-n-1))
    def bL(n): return 2*math.pi*R*nu*R**-n
    def a(n):  return 2*math.pi*nu*R*Lam1*R**-n
    q=Om  # |k|Om >= Om ; |k|/q = 1/Om
    # t-coefficients (per |k| t), worst case |k|=1 in 1/q factors
    B0t=bt(0)/q; B2t=(bt(2)+2*B3)/q; B1t=(bt(1)+B2t)/q
    B0L=bL(0)/q; B2L=bL(2)/q; B1L=(bL(1)+B2L)/q
    A0t=(B0t+a(0))/q; A2t=(B2t+a(2)+2*A3)/q; A1t=(B1t+a(1)+A2t)/q
    A0L=B0L/q; A2L=B2L/q; A1L=(B1L+A2L)/q
    low_t=(A0t+2*R*A1t+2*R*R*A2t)/(2*math.pi*R); low_L=(A0L+2*R*A1L+2*R*R*A2L)/(2*math.pi*R)
    Wout=math.sqrt(2*(1+R))
    mt=Wout*(low_t+rem); mL=Wout*low_L
    print(f"R={R}: Lam1/t={Lam1:.4g} A3={A3:.3g} B3={B3:.3g} rem={rem:.4g} low_t={low_t:.4g} low_L={low_L:.4g} | m_t={mt:.4g} m_L={mL:.4g}")
