# 294: off-diagonal Z1 budget against 291's NK condition (1-Z1)^2(1-eta)/K_tr >= 0.640 (arb).
from flint import arb
thr = arb("0.640")  # 291 §3, b = 294 (IND)
print("Z1_max = 1 - sqrt(0.640*K_tr/(1-eta))")
for Ktr in ["1","1.25","1.56"]:
    row=[]
    for eta in ["0","0.1","0.2","0.36"]:
        v = 1 - (thr*arb(Ktr)/(1-arb(eta))).sqrt()
        row.append(f"eta={eta}: {float(v.upper()) if v.upper()>0 else 'FAIL'}")
    print("K_tr",Ktr,row)
# odd-order parametrix A3 = A(I-E+E^2): Z2 price (1+e+e^2)^2 multiplies the threshold
print("A3 price: threshold 0.640*(1+e+e^2)^2 (must be <1 at eta=Z1=0, K_tr=1)")
for name,e in [("k=16 sqrt(2.1)",arb(2.1).sqrt()),("k=4 sqrt(5.2)",arb(5.2).sqrt()),("k=1 sqrt(48)",arb(48).sqrt()),("e=0.25 (needed)",arb("0.25"))]:
    p=(1+e+e*e)**2
    print(f"{name}: |E|={float(e.mid()):.3f} price={float(p.mid()):.2f} threshold={float((thr*p).mid()):.2f}")
# max |E| for which A3 route can pass with Z1(E^3)=0, eta=0, K_tr=1: (1+e+e^2) <= 1/0.8
import math
e=( -1+math.sqrt(1-4*(1-1/0.8)))/2
print("max |E| for A3 route (eta=Z1=0,K_tr=1):",e)
