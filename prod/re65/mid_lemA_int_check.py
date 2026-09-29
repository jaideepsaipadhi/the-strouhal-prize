from fractions import Fraction as F
PI=F(355,113)  # > pi (355/113-pi=2.67e-7>0, classical)
def sq_up(x):  # rational s with s^2>=x
    s=F(int(float(x)**.5*10**7)+1,10**7); assert s*s>=x; return s
def atanh_up(t,n=20):  # t rational in (0,1): partial sum + tail t^(2n+1)/((2n+1)(1-t^2))
    s=sum(t**(2*j+1)/(2*j+1) for j in range(n)); return s+t**(2*n+1)/((2*n+1)*(1-t*t))
ln2=2*atanh_up(F(1,3)); ln54=2*atanh_up(F(1,9)); ln5=ln54+2*ln2
k=F(25,2)
Nk=1+sq_up(PI*k/2)*(F(4,3)+1/k)
P2=PI/2; wake=PI/4*(2+1/(2*k))*(1+12)
K225=Nk/26**2+(P2+wake)/25
def KG(R): return F(1,2)*(2*sq_up(PI/2)+4+(ln2+(ln5*4 if R==25 else 2*ln2+4*ln5))+4*sq_up(PI*k/2)*sq_up(2*R)+sq_up(PI/2))/(1+R)
# ln(2kR)=ln(625) or ln(2500): 625=5^4, 2500=2^2 5^4
def KG(R):
    L=4*ln5 if R==25 else 2*ln2+4*ln5
    return F(1,2)*(3*sq_up(PI/2)+4+L+4*sq_up(PI*k/2)*sq_up(2*R))/(1+R)
for n,v in [("Nk",Nk),("P2",P2),("wake",wake),("K225",K225),("KG25",KG(25)),("KG100",KG(100)),("sum",KG(25)+KG(100))]: print(n,float(v))
print(K225<=F(9068,10000), KG(25)+KG(100)<=F(401,100))
