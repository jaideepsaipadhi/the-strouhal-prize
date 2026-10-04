# 54 §2 (C1): Stokes-pressure constants of the energy tail on the annulus 1<=r<=100.
#  gamma_m^2 := sup ||grad pi||^2 / ||grad omega||^2 over tail vorticities omega (mode m, omega(100)=0,
#     no-slip compatibility  int omega r^{1+-m} dr = 0), pi harmonic with d_n pi = d_tau omega (Neumann, 0 at r=100).
#  Exact: ||grad pi_m||^2 = m(1+e)/(1-e), e=100^{-2m}; the min of ||grad omega||^2 is a 4x4 Lagrange system in
#  span{r^m, r^-m, r^{m+2}, r^{2-m}} (closed-form power integrals).  mpmath, high precision (NOT interval) -> COMPUTED.
#  beta_m := ||(r-1) grad pi_m|| / ||grad pi_m||  (closed form),  leak_m := ||grad pi_m||_{r>1.5}/||grad pi_m||.
#  Flat-wall limit (m->inf): gamma^2 = 1/3 exactly (omega=(1-2y)e^{-y}, E=3).   < 1 min.
import mpmath as mp, sys
R1=100
def Ipow(p,a=1,b=R1):                       # int_a^b r^p dr
    p=mp.mpf(p); return mp.log(mp.mpf(b)/a) if p==-1 else (mp.mpf(b)**(p+1)-mp.mpf(a)**(p+1))/(p+1)
def energy(cs,ps,m,a=1,b=R1):              # int (w'^2 + m^2 w^2/r^2) r dr, w=sum c r^p
    return mp.fsum(ci*cj*(pi*pj+m*m)*Ipow(pi+pj-1,a,b) for ci,pi in zip(cs,ps) for cj,pj in zip(cs,ps))
def gamma2(m):
    mp.mp.dps=int(4.2*m)+60
    ps=[m,-m,m+2,2-m]
    A=mp.matrix(4,4); rhs=mp.matrix([1,0,0,0])
    for j,p in enumerate(ps):
        A[0,j]=1; A[1,j]=mp.mpf(R1)**p; A[2,j]=Ipow(p+1+m); A[3,j]=Ipow(p+1-m)
    c=mp.lu_solve(A,rhs); E=energy(list(c),ps,m)
    e=mp.mpf(R1)**(-2*m); P=m*(1+e)/(1-e)
    # pi = a r^m + b r^-m, a=b e, b=-1/(1-e)
    b=-1/(1-e); a=b*e
    num=mp.fsum(ci*cj*(pi*pj+m*m)*(Ipow(pi+pj+1)-2*Ipow(pi+pj)+Ipow(pi+pj-1)) for ci,pi in [(a,m),(b,-m)] for cj,pj in [(a,m),(b,-m)])
    far=energy([a,b],[m,-m],m,1.5,R1)
    return float(P/E),float(mp.sqrt(num/P)),float(mp.sqrt(far/P))
if __name__=="__main__":
    print(" m    gamma_m^2   beta_m   sqrt(2/((2m-1)(2m-2)))  leak(r>1.5)")
    rows=[]
    for m in [2,3,5,10,20,30,40,52,60,80,120,200,300]:
        g,bt,lk=gamma2(m); rows.append((m,g,bt,lk))
        print(f"{m:4d}  {g:.6f}   {bt:.5f}   {(2/((2*m-1)*(2*m-2)))**.5:.5f}   {lk:.3e}",flush=True)
    print(f"sup over computed m of gamma_m^2 = {max(r[1] for r in rows):.6f} ; flat limit 1/3 = {1/3:.6f}")
