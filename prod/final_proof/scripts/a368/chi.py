import numpy as np
exec(open('rnorm2.py').read().split("def run")[0])
n=1601; eta=np.linspace(-14,14,n); h=eta[1]-eta[0]
w=np.where(np.abs(eta)<=6,np.exp(eta**2/4),np.exp(9)*(np.abs(eta)/6)**6.92)
G=np.exp(-eta**2/4); Gp=-eta/2*G; Gpp=(eta**2/4-0.5)*G
pD=eta*G/2; pDp=(1-eta**2/2)*G/2; c1=-pD-eta*pDp/2
T=np.tril(np.ones((n,n)))*h; T-=np.eye(n)*h/2; T[:,0]-=h/2; T[0,0]=0
Fm=T[-1][None,:]-T; Jm=T-T[n//2][None,:]; D=np.diag; I=np.eye(n); S=Jm@Fm
D2=(np.diag(np.ones(n-1),1)-2*I+np.diag(np.ones(n-1),-1))/h**2; D1=(np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))/(2*h)
Lm=D2+D(eta/2)@D1+I
K=D(pDp)@S; M=D(G)+K; N=D(G)-D(c1)@Fm+D(pDp*eta/2)@Fm
B=-I+D(eta/2)@Fm
Gt=D(G)-2*Jm@D(Gp)-S@D(Gpp)
Wh=np.sqrt(w); Po=(I-I[::-1])/2; sel=slice(8,n-8)
def nrm(A): X=(Wh[:,None]*A/Wh[None,:])@Po; return np.linalg.norm(X[sel][:,sel],2)
e0=0.16716
for s in (-1,1):
    direct=K@np.linalg.solve(I+s*e0*M, Lm+s*e0*N)
    chi=D(pDp)@np.linalg.solve(I+s*e0*(Gt+S@D(pDp)), B+s*e0*S@N)
    print(s,"||KG|| direct",round(nrm(direct),4)," via chi",round(nrm(chi),4)," diff",round(nrm(direct-chi),5))
# identity check S G psi == Gt S psi on random smooth odd psi
psi=np.sin(eta)*np.exp(-eta**2/3); print("SG vs Gt S:",np.abs((S@(G*psi)-Gt@(S@psi))[200:-200]).max())
