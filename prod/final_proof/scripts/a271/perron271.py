# 271: unified far-field majorant matrix; Perron root vs A1; IND (float). usage: python3 perron271.py [Omega D]
import sys, numpy as np
from math import sqrt, pi, e, exp, log
nu=2/65; R=200.0
Om=float(sys.argv[1]) if len(sys.argv)>1 else 0.45660
D =float(sys.argv[2]) if len(sys.argv)>2 else 1.4557
lam=lambda k:(1-np.sqrt(1+4j*nu*k*Om))/(2*nu)
kap=[None]+[-lam(k).real for k in (1,2,3,4)]
g1 = 4.75e-3 if Om>0.45 else 3.83e-3          # 242 IND (beta 1/8)
gam=[None,g1,kap[2],kap[3],kap[4]]               # 242: gamma_k >= kappa_k, k>=2
Cb=(pi/0.125)**0.25/sqrt(2); pre=Cb/sqrt(R); deta=0.71/sqrt(nu*R)
Cl=lambda l:pre*(abs(lam(l))+deta)                 # velocity(j) x gradient(l), c_J=1
def G(a,b):   # sup_s int_0^s e^{-a(s-t)} e^{-bt} dt, a>0,b>=0
    if b==0: return 1/a
    if abs(a-b)<1e-14: return 1/(e*a)
    s=log(a/b)/(a-b); return (exp(-b*s)-exp(-a*s))/(a-b)
# Reynolds window ratio r_w (non-decaying h_1 vs street decay): S ~ x^{1/2} e^{-p g1 (x-R)}
t=np.linspace(0,1,20001); x=R*np.exp(t)
Dw=lambda p: sqrt(np.trapezoid(x*np.exp(-2*p*g1*(x-R)),t))
rw=Dw(1)/Dw(2)
s_w=0.10; Mn=1.625e-2/0.155                        # 261 unweighted wake column (N1=N0); 221 ||M||/eps
def mat(A1,cJ,cN):
    a1=A1
    a2=cJ*2*Cl(1)*a1*a1*G(gam[2],2*g1)            # slaved x_2 amplitude (Lemma-N form, exact-Duhamel gain)
    C21=cJ*(Cl(1)+Cl(2)); C12=cJ*(Cl(1)+Cl(2)); C31=cJ*(Cl(1)+Cl(3))
    M=np.zeros((4,4))                               # index 0,1,2,3(=k>=3 lumped)
    M[0,1]=2*cN*rw*a1
    M[0,2]=2*cN*rw*a2
    M[1,0]=(abs(lam(1))+Mn)*s_w*a1*G(g1,g1)
    M[2,0]=(abs(lam(2))+Mn)*s_w*a2*G(gam[2],2*g1)
    M[1,1]=C21*a2*G(g1,2*g1)
    M[2,1]=2*cJ*Cl(1)*a1*G(gam[2],g1)
    M[1,2]=C21*a1*G(g1,g1)
    M[3,1]=C12*a2*G(gam[3],2*g1)
    M[3,2]=C12*a1*G(gam[3],g1)
    M[2,3]=C31*a1*G(gam[2],g1)
    M[3,3]=cJ*(Cl(1)+Cl(4))*a1*G(gam[4],g1)
    return M,a2
def rho(M): return max(abs(np.linalg.eigvals(M)))
def thresh(cJ,cN):
    lo,hi=0.0,10.0
    for _ in range(80):
        m=(lo+hi)/2
        (lo,hi)=(m,hi) if rho(mat(m,cJ,cN)[0])<1 else (lo,m)
    return lo
print(f"Omega={Om} D={D} lam1={lam(1):.6f} lam2={lam(2):.6f} lam3={lam(3):.6f}")
print("kappa",[f"{k:.4e}" for k in kap[1:]],"gamma1",g1," C_beta",round(Cb,4)," r_w",round(rw,3))
print("C11(cJ=1)",round(Cl(1),4),"C_{2,-1}+C_{-1,2}",round(Cl(1)+Cl(2),4),
      " G(g2,g1)",round(G(gam[2],g1),2)," G(g1,g1)",round(G(g1,g1),2)," G(g2,2g1)",round(G(gam[2],2*g1),2))
sc={"model-cancel (cJ .15, cN .023)":(0.15,0.023),"model-twist (cJ .15, cN .146)":(0.15,0.146),
    "cJ .21, cN .146":(0.21,0.146),"modulus (cJ 1, cN .97)":(1.0,0.97)}
for name,(cJ,cN) in sc.items():
    out=[]
    for A1 in (0.3,0.86,1.63):
        M,a2=mat(A1,cJ,cN); r=rho(M)
        loop01=M[0,1]*M[1,0]; loop12=M[1,2]*M[2,1]
        out.append(f"A1={A1}: rho={r:.3g} (loop01 {loop01:.3g}, loop12 {loop12:.3g}, a2 {a2:.3g})")
    print(name, "| A1* =",round(thresh(cJ,cN),4)); [print("   ",o) for o in out]
    if name.startswith("model-twist"):
        M,_=mat(0.3,cJ,cN); w,V=np.linalg.eig(M); i=np.argmax(abs(w)); v=abs(V[:,i].real); print("    Perron weights (A1=0.3, right vec, norm k=1):",np.round(v/v[1],4))
# ---- Volterra/Groenwall route: Q_kl = coefficient / (decay rate of the x-bar factor); Gamma = exp(rho(Q)) (optimal weights = Perron vector)
def Qmat(A1,cJ,cN):
    a1=A1; a2=cJ*2*Cl(1)*a1*a1*G(gam[2],2*g1)
    C21=cJ*(Cl(1)+Cl(2)); C31=cJ*(Cl(1)+Cl(3))
    Q=np.zeros((4,4))
    Q[0,1]=2*cN*rw*a1; Q[0,2]=2*cN*rw*a2
    Q[1,0]=(abs(lam(1))+Mn)*s_w*a1/g1; Q[2,0]=(abs(lam(2))+Mn)*s_w*a2/(2*g1)
    Q[1,1]=C21*a2/(2*g1); Q[2,1]=2*cJ*Cl(1)*a1/g1; Q[1,2]=C21*a1/g1
    Q[3,1]=C21*a2/(2*g1); Q[3,2]=C21*a1/g1; Q[2,3]=C31*a1/g1; Q[3,3]=cJ*(Cl(1)+Cl(4))*a1/g1
    return Q
print("--- Groenwall/Volterra: Gamma = exp(rho(Q))")
for name,(cJ,cN) in sc.items():
    row=[]
    for A1 in (0.3,0.86,1.63):
        q=rho(Qmat(A1,cJ,cN)); row.append(f"A1={A1}: rho(Q)={q:.3g}, Gamma={exp(q):.3g}")
    lo,hi=0,10
    for _ in range(80):
        m=(lo+hi)/2; (lo,hi)=(m,hi) if rho(Qmat(m,cJ,cN))<log(10) else (lo,m)
    print(name,"| A1 for Gamma<=10:",round(lo,4)); [print("   ",r) for r in row]
print("--- core {0,1,2} inverted exactly (Gamma_core as parameter); tail = k>=3 lump")
for name,(cJ,cN) in sc.items():
    for A1 in (0.3,0.86,1.63):
        M,_=mat(A1,cJ,cN); t_in=M[3,1]+M[3,2]; t_out=M[2,3]; d=M[3,3]
        # Z1 bound with core inverse norm Gamma_c: tail Schur complement  d + Gamma_c*t_out*t_in  (+ core entries none)
        print(f"{name:32s} A1={A1}: M33={d:.3g} in(1,2->3)={t_in:.3g} out(3->2)={t_out:.3g}  Z1(Gc=1,3,10)="
              +", ".join(f"{d+Gc*t_out*t_in:.3g}" for Gc in (1,3,10)))
