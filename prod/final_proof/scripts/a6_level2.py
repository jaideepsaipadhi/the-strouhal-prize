# A6 / doc 71: sizing of the tail coercivity with Theorem 71-L2 (weighted global level 2 for the angular tail).
# Constants c_M = M/(M-2) and the effective angular Lambda are evaluated in arb (python-flint); radial Lambda_r,e are the
# COMPUTED-RIGOROUS 61 values (poinc_bubble.json).  Local sups G_sym, G_full = 2 G_sym are the 54 ASSUMED values (INDICATIVE).
import json, math
from flint import arb, ctx
ctx.prec=256
nu=arb(2)/65
edges=[1,1.5,2.5,4]+list(range(12,101,8))
def Gs(b): return 5.5 if b<=1.5 else 2.5 if b<=4 else 0.6 if b<=30 else 0.07
J=json.load(open('poinc_bubble.json'))['elements']
def lam_r(a,b,p):
    for d in J:
        if abs(d['a']-a)<1e-9 and abs(d['b']-b)<1e-9 and d['p']==p:
            # rigorous: Lambda_r = 1/(h sqrt(lam_q)), lam_q exact rational upper bound
            num,den=map(int,d['lam_q'].split('/'))
            return 1/(arb(d['h'])*(arb(num)/den).sqrt())
    return None
PT=[8,12,16,24,32,48,64]
t1=arb('0.188'); Lw=arb('175.3')          # 54 headline: Q_e <= t1 on all elements; wall Lambda set by q_pi
els=list(zip(edges[:-1],edges[1:]))
target=[]
for a,b in els:
    L=((arb(Gs(b))*3)/(nu*t1)).sqrt()     # (G_sym+G_full)/(nu L^2) <= t1
    if b==1.5: L=Lw
    target.append(L)
def cM(M): return arb(M)/(M-2)
def ang_ok(M):   # effective angular Lambda^2 for G_sym term and Lambda1*Lambda2 for G_full term, per element
    return all(arb(M+1)**2/(cM(M)*b*b) >= L*L and arb(M)*(M+1)/(cM(M).sqrt()*b*b) >= L*L for (a,b),L in zip(els,target))
M=3
while not ang_ok(M): M+=1
print(f"nu=2/65. Targets Lambda_e (54 headline, Q_e<=0.188; wall 175.3 from q_pi):")
print(" element      G_sym  target   b_e*target   p_e(min tabulated)  Lambda_r,e(p_e)  [certified]")
rows=[]; Q_s=arb(0); Q_f=arb(0)
for (a,b),L in zip(els,target):
    pe=None
    for p in PT:
        lr=lam_r(a,b,p)
        if lr is not None and lr>=L: pe=p; break
    h=(b-a)/2
    if pe is None:
        pest=math.ceil(float(L.mid())*0.9716*h)
        print(f" [{a:5.1f},{b:5.1f}] {Gs(b):5.2f} {float(L.mid()):7.2f} {float(L.mid())*b:9.1f}     >64 (est p~{pest}, UNCERTIFIED; or split element)")
        lr=lam_r(a,b,64); pe='>64'
    else:
        print(f" [{a:5.1f},{b:5.1f}] {Gs(b):5.2f} {float(L.mid()):7.2f} {float(L.mid())*b:9.1f}     {pe:4d}                {float(lr.mid()):8.3f}")
    rows.append((a,b,pe,lr))
print(f"\nGlobal angular cut: minimal M with (M+1)/(b_e sqrt(c_M)) >= Lambda_e and sqrt(M(M+1)/sqrt(c_M))/b_e >= Lambda_e: M = {M}, Np = 2M+1 = {2*M+1}")
print(f"  c_M = M/(M-2) = {cM(M).str(10)}")
# resulting Q (with the max structure of 71 §4) using the ACTUAL p_e (for [4,12] the p=64 value, flagged)
a_s=arb(0); rf=arb(0)
for (a,b,pe,lr),L in zip(rows,target):
    G=arb(Gs(b)); Gf=2*G
    a_s=max(a_s, G/lr**2, cM(M)*G*b*b/arb(M+1)**2)
    rf =max(rf, Gf/lr**2, cM(M).sqrt()*Gf*b*b/(arb(M)*(M+1)))
Q=(a_s+rf)/nu
print(f"  Q = (a_s + sqrt(a_f))/nu = {Q.str(8)}   (target 0.188; excess only from [4,12] if p>64 not certified)")
# with [4,12] split into [4,8],[8,12] (h=2): radial need p ~ L*C_P*h
L412=float(target[3].mid())
print(f"  [4,12] alternatives: p ~ {math.ceil(L412*0.9716*4)} (needs P1 extension to p=72/80), or split into h=2 elements: p ~ {math.ceil(L412*0.9716*2)} (needs P1 rerun for the new rho=2.0/5.0 elements: ~160 s)")
# comparisons
Lglob=((arb(11.2)*2)/(nu*arb('0.3'))).sqrt()
print(f"\nReferee C61-1 global fallback: Lambda = {float(Lglob.mid()):.1f} -> M ~ {float(Lglob.mid())*100:.0f}.  Theorem 71-L2: M = {M}  (x{float(Lglob.mid())*100/M:.1f} smaller)")
print(f"54 headline used M = ceil(6.03*100) = 603 (angular Lambda = M/b_e): 71-L2 costs M/603 = {M/603:.4f}")
# wall-only use in q_pi (54 §2.2): ||grad u||_w <= ||Du|| * b_w sqrt(c_M)/(M+1)
print(f"q_pi wall term: effective Lambda_w (angular, weight 1_wall) = {float(((arb(M+1))/(arb(1.5)*cM(M).sqrt())).mid()):.1f} >= 175.3: {bool((arb(M+1))/(arb(1.5)*cM(M).sqrt())>=Lw)}")
