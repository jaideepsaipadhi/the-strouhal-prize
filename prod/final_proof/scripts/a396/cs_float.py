import numpy as np, sys
nu=0.04; Om=0.3825
def ops(r):
    n=len(r); h=np.diff(r); D1=np.zeros((n,n)); D2=np.zeros((n,n))
    for i in range(1,n-1):
        hm,hp=h[i-1],h[i]
        D1[i,i-1]=-hp/(hm*(hm+hp)); D1[i,i]=(hp-hm)/(hm*hp); D1[i,i+1]=hm/(hp*(hm+hp))
        D2[i,i-1]=2/(hm*(hm+hp)); D2[i,i]=-2/(hm*hp); D2[i,i+1]=2/(hp*(hm+hp))
    # one-sided first derivative at ends (2nd order)
    h0,h1=h[0],h[1]; D1[0,0]=-(2*h0+h1)/(h0*(h0+h1)); D1[0,1]=(h0+h1)/(h0*h1); D1[0,2]=-h0/(h1*(h0+h1))
    a,b=h[-1],h[-2]; D1[-1,-1]=(2*a+b)/(a*(a+b)); D1[-1,-2]=-(a+b)/(a*b); D1[-1,-3]=a/(b*(a+b))
    return D1,D2,h
def ratio(m,k,N=600):
    lam=1j*k*Om; d=np.sqrt(nu/abs(lam)); R=1+min(80,25+20/m)
    s=np.linspace(0,1,N); r=1+(R-1)*(np.sinh(7*s)/np.sinh(7))
    D1,D2,h=ops(r); n=N; Lm=D2+np.diag(1/r)@D1-np.diag(m*m/r**2); I=np.eye(n)
    Z=np.zeros((n,n),complex); A=np.block([[Lm.astype(complex),I.astype(complex)],[Z,lam*I-nu*Lm]])
    rhsB=np.vstack([np.zeros((n,n)),-Lm])  # q=-Lm chi
    bc=[0,n-1,n,2*n-1]  # replace eq rows: psi-eq rows 0,n-1 ; omega-eq rows 0,n-1 (omega eq at boundary not imposed)
    A[0]=0;A[0,0]=1; A[n-1]=0;A[n-1,n-1]=1
    A[n]=0;A[n,:n]=D1[0]; A[2*n-1]=0;A[2*n-1,:n]=D1[-1]
    rhsB[[0,n-1,n,2*n-1]]=0
    S=np.linalg.solve(A,rhsB.astype(complex)); v=S[n]  # omega at wall
    w=np.zeros(n); w[1:-1]=(r[2:]-r[:-2])/2; w[0]=h[0]/2; w[-1]=h[-1]/2
    M=2*np.pi*(D1.T@np.diag(w*r)@D1+np.diag(w*m*m/r))+1e-14*np.eye(n)
    return nu**2*2*np.pi*m*np.real(v.conj()@np.linalg.solve(M,v))
for k in [int(a) for a in sys.argv[1:]]:
    res=[(ratio(m,k),m) for m in [1,2,4,8,16,32,64,128]]
    print(k,[ (m,round(x,4)) for x,m in res], 'max', max(res))
