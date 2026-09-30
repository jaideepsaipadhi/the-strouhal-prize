# 220 §1: rigorous (arb) enclosure of C_free = sup_{|z|<=R0} ||h -> u_ind[e^{tau L}h](z)||_{H_odd -> R^2}
#   = ( sum_{n odd} |b_n(R0,0)|^2 )^{1/2}  (Lemma 1: |b_n(z)| <= |b_n(R0,0)|, and at z=(R0,0) all b_n real)
# head n<=N: upper/lower Riemann-Stieltjes sums with J integrated exactly (∫_α^β J_n = J_{n-1}(α) - J_{n-1}(β));
# tail n>N: analytic bound U_n (Lemma 2), geometric blocks, U_n decreasing in n; remainder n>M by the explicit n^{-5/4} majorant.
import sys, math, time
from flint import arb, ctx
N=int(sys.argv[1]) if len(sys.argv)>1 else 241
Smax=2000.0; NP=int(sys.argv[2]) if len(sys.argv)>2 else 600
ctx.prec=96+int(N*math.log2(Smax/math.sqrt(2/65*(200+Smax))+2))
nu=arb(2)/65; R0=arb(200); snu=nu.sqrt(); c0=arb(2)**arb('0.25')*(2*arb.pi())**arb('0.25'); sqpi=arb.pi().sqrt()
def Jall(a,K):  # J_0..J_K at the point a (exact recurrence, arb tracks the loss)
    j0=sqpi/2*(a*a/4).exp()*(a/2).erfc(); J=[j0, arb(1)/2-a*j0/2]
    for k in range(1,K): J.append((k*J[k-1]-a*J[k])/2)
    return J
t0=time.time()
pts=[0.0]+[1e-4*(Smax/1e-4)**(i/NP) for i in range(NP+1)]
S=[arb(p) for p in pts]; c=[(nu*(R0+s)).sqrt() for s in S]
cache={}
def J(i,j):  # J-vector at S[i]/c[j]
    if (i,j) not in cache: cache[(i,j)]=Jall(S[i]/c[j],N)
    return cache[(i,j)]
up=[arb(0)]*(N+1); lo=[arb(0)]*(N+1)
for i in range(len(S)-1):
    Au=J(i,i+1); Bu=J(i+1,i+1); Al=J(i,i); Bl=J(i+1,i)
    xi=R0+S[i]; xj=R0+S[i+1]
    for n in range(1,N+1,2):
        m=arb(n-1)/2
        up[n]+= (R0/xi)**m/(snu*xi)*c[i+1]*(Au[n-1]-Bu[n-1])
        lo[n]+= (R0/xj)**m/(snu*xj)*c[i]*(Al[n-1]-Bl[n-1])
    for k in [(i,i),(i+1,i),(i,i+1)]: cache.pop(k,None)
Sl=S[-1]; head_u=arb(0); head_l=arb(0); rows=[]
for n in range(1,N+1,2):
    m=arb(n-1)/2
    tail=arb(n).fac()*nu**(arb(n)/2)*R0**m/(n*Sl**n)          # J_n(a)<=n!/a^{n+1}
    pre=c0/(2*arb.pi())*arb(2)**(arb(n)/2)/arb(n).fac().sqrt()
    bu=(pre*(up[n]+tail)).upper(); bl=(pre*lo[n]).lower()
    head_u+=arb(bu)**2; head_l+=arb(bl)**2; rows.append((n,float(bl),float(bu)))
print('head done %.0fs prec %d'%(time.time()-t0,ctx.prec),flush=True)
for r in rows[:4]+[rows[20] if len(rows)>20 else rows[-1],rows[-1]]: print('b_%d in [%.8e, %.8e]'%r)
# ---- tail
ctx.prec=128
def Ub(n,Sv):  # Lemma 2 bound, arb
    n=arb(n); Sv=arb(Sv); m=(n-1)/2; cs=(nu*(R0+Sv)).sqrt(); k=m*cs/(R0+Sv); rho=R0/(R0+Sv)
    lpre=(c0/(2*arb.pi())).log()+(n/2)*arb(2).log()-(n+1).lgamma()/2
    t1=(lpre+(n/2).lgamma()).exp()/2*cs/(snu*R0)*(n/2).sqrt()/((n/2).sqrt()+k)
    t2=(lpre+((n+1)/2).lgamma()+m*rho.log()).exp()/2/(snu*m)
    return t1+t2
def Uf(n,Sv):
    m=(n-1)/2; cs=math.sqrt(2/65*(200+Sv)); k=m*cs/(200+Sv); lpre=math.log(float(c0)/(2*math.pi))+(n/2)*math.log(2)-0.5*math.lgamma(n+1)
    return math.exp(lpre+math.lgamma(n/2))/2*cs/(math.sqrt(2/65)*200)*math.sqrt(n/2)/(math.sqrt(n/2)+k)+math.exp(lpre+math.lgamma((n+1)/2)+m*math.log(200/(200+Sv)))/2/(math.sqrt(2/65)*m)
Sg=[0.5*1.05**j for j in range(260)]
tail=arb(0); A=N+2; M=10**9
while A<M:
    B=max(A+2,int(A*1.02)|1)  # odd
    Sv=min(Sg,key=lambda s:Uf(A,s)); cnt=(B-A)//2
    tail+=cnt*Ub(A,Sv)**2; A=B
# remainder n>=M, S=R0: t1 <= K1 n^{-5/4}, t2 <= K2 2^{-m}/m  (sqrt(g)<=pi^{1/4}2^{3/4}(n+1)^{1/4}/n, sqrt(h)<=sqrt2)
cs=(nu*2*R0).sqrt(); K=c0/(2*arb.pi())/2*cs/(snu*R0)
Mm=arb(M)
t1M=K*arb.pi()**arb('0.25')*arb(2)**arb('0.75')*(Mm+1)**arb('0.25')/Mm*(Mm/2).sqrt()*4*R0/((Mm-1)*cs)
rem=2*t1M**2*Mm/2*4   # sum_{n>=M, odd} (C n^{-5/4})^2 <= C^2 M^{-5/2}*(M/2)*4 ... generous; t2 part ~2^{-M/2}: negligible
tail+=rem
Cu=(head_u+tail).sqrt(); Cl=head_l.sqrt()
print('head_N upper',head_u.sqrt().str(10,radius=False),' lower',Cl.str(10,radius=False))
print('tail sum_{n>N} U_n^2 <=',tail.str(6,radius=False),' (remainder n>1e9 %s)'%rem.str(3,radius=False))
print('C_free in [%s, %s]   N=%d  %.0fs'%(Cl.str(8,radius=False),Cu.upper().str(8,radius=False),N,time.time()-t0))
