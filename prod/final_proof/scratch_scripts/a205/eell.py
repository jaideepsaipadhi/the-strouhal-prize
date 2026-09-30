# 205 §2: eps_ell total in window norms (arb) and the window-forcing constant Gamma_win for the k1 class (gap g1).
from flint import arb, ctx
ctx.prec=100
nu=arb(2)/65; R0=arb(200); q=nu/R0; c2=arb(3).sqrt(); c4=arb(360).sqrt()/4
def up(x): return float(arb(x.upper()).mid())
Dt=arb(1); h=arb('1.0365'); m3=arb('32.02')
for lam in ['0','1','2','5','10']:
    L=arb(lam)
    tot=q*((1+c4)*(Dt+h)+(1+2*c2+c4)*L+1+c4*m3)
    print('D_L/D=%-3s eps_ell/D <= %.5f  [S_tau %.5f, LS %.5f, S %.6f, m3 %.5f]'%(lam,up(tot),up(q*(1+c4)*(Dt+h)),up(q*(1+2*c2+c4)*L),up(q),up(q*c4*m3)))
print('m3 = 34.39 variant (200):', up(q*((1+c4)*(Dt+h)+1+c4*arb('34.39'))))
# window-forcing constant: y' <= mu y + s, sup y <= sum_j ||e^{int mu}||_{L2(win j)} ||s||_win
D=arb('1.3635'); A=D/(4*arb.pi()*nu).sqrt(); e0=A/R0.sqrt(); Tb=arb('1.6754'); Cb=arb('2.6629')
def mu(t,g):
    e=e0*(-t/2).exp(); k=e*Cb/(1-e*Cb); cc=(Tb/2+1)/(1-e*Tb); return e*cc-(1-k)*g
for g in ['0.9078','0.5','0.2']:
    g=arb(g); N=40; best=arb(0)
    for T in range(1,41):   # t = T (integer windows ending at t); int_s^t mu <= sum of left-end frozen values on 1/20 steps
        tot=arb(0)
        for j in range(T):
            acc=arb(0); s2=arb(0); M=20
            # window [t-j-1, t-j]; exponent int_s^t mu for s in window: upper by stepping backward from t
            # precompute cumulative from t down to t-j
            cum=arb(0)
            for i in range(j*M):
                u=arb(T)-arb(i+1)/M; cum+=mu(u,g)/M
            for i in range(M):
                u=arb(T)-j-arb(i+1)/M; cum+=mu(u,g)/M; s2+=(2*cum).exp()/M
            tot+=s2.sqrt()
        best=tot if tot.upper()>best.upper() else best
    Mf=((1-(-2*g).exp())/(2*g)).sqrt()/(1-(-g).exp())
    print('gap %.4f  Gamma_win(exact Gronwall, t<=40) %.4f   /(1-e0 Tb) -> %.4f   asymptotic Mf(g) %.4f'%(up(g),up(best),up(best/(1-e0*Tb)),up(Mf)))
