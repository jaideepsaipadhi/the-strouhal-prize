"""324: weighted Z2 rows of the street312 core (MODEL beta, IND). Row k: Gdiag_k * 2*sum_j |beta(j,k-j)| w_j w_{k-j} / w_k * (R0 if k==0).
Optimises the block weights w (w_1 = 1 normalisation) for the quantity Bhat_w^2 Z2_w Y_w under the stated model of Bhat_w and Y_w."""
import math, numpy as np, itertools, json, sys
nu=2/65; Om=0.4392314457; R0=300.; KC=8; CN=float(sys.argv[1]) if len(sys.argv)>1 else 0.146; kap0=0.01511
s_w,eps,M1=0.10,0.155,1.625e-2; Mn=M1/eps; g1=3.96e-3; CJ1,CJ2=0.43,0.15
lamp=lambda k:(1-np.sqrt(1+4j*nu*abs(k)*Om))/(2*nu)
gam=lambda k: g1 if abs(k)==1 else -lamp(k).real
Cb=(math.pi/0.125)**0.25/math.sqrt(2); pre=Cb/math.sqrt(R0); deta=0.71/math.sqrt(nu*R0)
def Lam(l):
    L=lamp(l); c=abs(1-eps-2*nu*L); Ml=M1*abs(lamp(1))/abs(L); return abs(L)*(1+eps/c)+Ml/c+2*gam(l)
Cold=lambda j: pre*(abs(lamp(j))+deta); Cnew=lambda l: pre*(Lam(l)+deta); cJ=lambda j: CJ1 if abs(j)==1 else CJ2
sig=lambda k:(abs(lamp(k))+Mn*abs(lamp(1))/abs(lamp(k)))*s_w*1.25
def beta(j,l):
    if j==0 and l==0: return 0.
    if j==0: return -sig(l)/2
    if l==0: return -sig(j)/2
    if j==-l: return -kap0*CN/2*(cJ(j)*(Cold(abs(j))+Cnew(abs(j))))/(cJ(1)*(Cold(1)+Cnew(1)))
    return -.25*(cJ(j)*(Cold(abs(j))+Cnew(abs(l)))+cJ(l)*(Cold(abs(l))+Cnew(abs(j))))
G={0:1.7,1:565.,2:103.}
for k in range(3,KC+1): G[k]=103.*gam(2)/gam(k)   # IND extrapolation, replace by solver Gdiag
ks=range(-KC,KC+1)
def rows(w):
    W=lambda k: w[abs(k)]
    return {k: G[k]*2*sum(abs(beta(j,k-j))*W(j)*W(k-j) for j in ks if abs(k-j)<=KC)/W(k)*(R0 if k==0 else 1) for k in range(0,KC+1)}
w1={k:1. for k in range(KC+1)}; r=rows(w1)
print("CN",CN,"unweighted Z2 rows:",{k:round(v,3) for k,v in r.items()},"Z2=",round(max(r.values()),2))
best=None
for a0 in np.geomspace(1e-2,1e3,121):
  for a2 in np.geomspace(1e-2,1e2,61):
    w={0:a0,1:1.}; 
    for k in range(2,KC+1): w[k]=a2**(k-1)
    z=max(rows(w).values())
    if best is None or z<best[0]: best=(z,a0,a2)
print("min_w Z2_w = %.3f at w0=%.3g, w_k=%.3g^(k-1)"%best)
w={0:best[1],1:1.}; 
for k in range(2,KC+1): w[k]=best[2]**(k-1)
print("rows at optimum:",{k:round(v,3) for k,v in rows(w).items()})

# ---- joint objective (needs the solver dump: block norms of A_N by |k|, per-|k| residuals) ----
# usage: python3 z2w324.py CN blocks.json   with blocks.json = {"Gblk": [[||A_{kl}||_W]_{l=0..KC}]_{k=0..KC} (|k|-folded, weighted row sums),
#                                                    "Gdiag": {k: ..}, "Yk": [Y_k (diag-propagated, per |k|)], "Zk": Z_K, "r": r}
if len(sys.argv) > 2:
    d = json.load(open(sys.argv[2])); Gb = np.array(d['Gblk']); Yk = np.array(d['Yk'])
    for k, v in d.get('Gdiag', {}).items(): G[int(k)] = float(v)
    fac = (1+d.get('Zk', 0.))/(1-d.get('r', 0.))
    def phi(w):
        wv = np.array([w[k] for k in range(KC+1)])
        Bh = fac*max((Gb[k]*wv).sum()/wv[k] for k in range(KC+1))
        Z2w = max(rows(w).values()); Yw = max(Yk/wv)
        return Bh, Z2w, Yw, 4*Bh*Bh*Z2w*Yw, 1/(4*Bh*Bh*Z2w)
    best = None
    for a0 in np.geomspace(1e-2, 1e2, 81):
        for q in np.geomspace(1e-3, 1, 81):
            w = {0: a0, 1: 1.}; w.update({k: q**(k-1) for k in range(2, KC+1)})
            v = phi(w)
            if best is None or v[3] < best[0][3]: best = (v, a0, q)
    (Bh, Z2w, Yw, disc, thr), a0, q = best
    print(f"JOINT: w0={a0:.3g} q={q:.3g}  Bhat_w={Bh:.4g} Z2_w={Z2w:.4g} Y_w={Yw:.3e}  4B^2Z2Y={disc:.3e}  Y-threshold={thr:.3e}")
