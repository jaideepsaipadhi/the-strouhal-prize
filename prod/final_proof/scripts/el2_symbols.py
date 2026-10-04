# 133: whole-plane Oseen-about-e1 symbol constants at lambda=ik*Om in L2-type norms (float, IND)
# s(xi) = i(k Om + xi1) + nu|xi|^2 ; Leray part has norm 1 on div-free fields, so scalar symbol governs.
import numpy as np, json, sys
from scipy.optimize import minimize
nu=2/65; Om=0.436271
def grid_sup(f, k):
    kO=k*Om; best=(-1,None)
    # dense polar grid around resonance xi=(-kO,0) and globally
    for r in np.concatenate([np.geomspace(1e-4,1e4,4000)]):
        th=np.linspace(-np.pi,np.pi,721)
        x1=r*np.cos(th); x2=r*np.sin(th); v=f(x1,x2,kO)
        i=np.argmax(v)
        if v[i]>best[0]: best=(v[i],(x1[i],x2[i]))
    res=minimize(lambda p:-f(np.array([p[0]]),np.array([p[1]]),kO)[0],best[1],method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-14,'maxiter':4000})
    return max(best[0],-res.fun)
def absS(x1,x2,kO): return np.hypot(kO+x1, nu*(x1*x1+x2*x2))
out={}
beta_list=[0.1,0.3,1.0]
wake={100:0.2165,300:0.1256,1000:0.0689}   # sup_{r>=R_w}|w_0| (122, Oseen plug-in)
print("k  1/sigma_k  closed:1/(nu kO)^?   C_F0=sup|xi|/|s|  1/(nu kO)   C_F1(b)=sup|xi|sqrt(b^2+|xi|^2)/|s| [b=.1,.3,1]   C_L1(b)")
for k in [1,2,3,4,8,16,32,64,128,290,1000]:
    inv_sig=grid_sup(lambda a,b,kO:1/absS(a,b,kO),k)
    CF0=grid_sup(lambda a,b,kO:np.hypot(a,b)/absS(a,b,kO),k)
    CF1=[grid_sup(lambda a,b,kO,B=B:np.hypot(a,b)*np.sqrt(B*B+a*a+b*b)/absS(a,b,kO),k) for B in beta_list]
    CL1=[grid_sup(lambda a,b,kO,B=B:np.sqrt(B*B+a*a+b*b)/absS(a,b,kO),k) for B in beta_list]
    rows={R:2*w*CF0 for R,w in wake.items()}
    out[k]=dict(inv_sigma=inv_sig,CF0=CF0,CF1=CF1,CL1=CL1,plain_wake_row=rows)
    print(f"{k:5d} {inv_sig:10.3f} {1/(nu*(k*Om)**2):10.3f} {CF0:10.4f} {1/(nu*k*Om):10.4f} ",
          " ".join(f"{c:9.3f}" for c in CF1)," | "," ".join(f"{c:9.3f}" for c in CL1),
          " | plain-Oseen wake row 2 sup|w| C_F0 (R_w=100/300/1000):"," ".join(f"{v:.3f}" for v in rows.values()))
# Neumann threshold for plain Oseen in L2 (row<1/2): 2 w/(nu k Om)<1/2
for R,w in wake.items():
    print(f"R_w={R}: plain-Oseen L2 wake row<1/2 needs k > 4w/(nu Om) = {4*w/(nu*Om):.1f}")
# algebra: ||u v||_2 <= ||u||_4||v||_4, ||u||_4^2 <= 2^{-1/2}||u|| ||grad u|| <= ||u||_{H1b}^2/(2 sqrt2 b)
for B in beta_list: print(f"beta={B}: Ladyzhenskaya algebra coeff 1/(2sqrt2 b) = {1/(2*np.sqrt(2)*B):.4f};  Agmon sup<= ||(b^2-Lap)f||/(2 sqrt(pi) b) coeff {1/(2*np.sqrt(np.pi)*B):.4f}")
json.dump(out,open('el2_symbols.json','w'),indent=1,default=float)
