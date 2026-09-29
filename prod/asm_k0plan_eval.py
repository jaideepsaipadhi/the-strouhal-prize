# asm_k0plan_: closed-form evaluation only (<1 s). INDICATIVE inputs.
from math import sqrt
nu,U,G,C,Om=0.04,1.18,2.624,3.24,0.38249; Y0=U*sqrt(G/nu)+C
def dQ(k0,kmin):
    ka=G/(nu*kmin**2)
    if ka>=1: return None
    w=k0*Om; mt=w*sqrt(1-ka)-Y0
    if mt<=0: return None
    e=1/(nu*kmin**2-G); A=1+e*w*sqrt(1-ka)
    t=(U/sqrt(nu)+sqrt(U*U/nu+4*mt*A))/(2*mt); return t*t
def dS(k0,kmin,a,c,Gh=3.0):
    kh=Gh/(nu*kmin**2)
    if kh>=1: return None
    nup=nu*(1-kh); s=a+c/kmin; g=s*s/nup; lam=1+s/(nup*kmin)
    mS=k0*Om-U*sqrt((G+g)/nu)-C-g
    if mS<=0: return None
    t=(U*sqrt(lam/nu)+sqrt(U*U*lam/nu+4*mS*lam))/(2*mS)
    return sqrt(t**4+((s*t*t/nup+1/(nup*kmin))/kmin)**2)
def close(d,gB,a=75,b=2.4,c=2.4,Cw=2.22,xb=6.35):
    th=gB*b*c*d
    if th>=1: return th,None,None
    BP=(a+gB*b*d)/(1-th); BQ=d*(1+c*BP); beta=a+(gB*b+1)*BQ
    B=1+(1+xb)*(BP+BQ+Cw*beta); return th,B,1/(2*B*B)
def mn(*v):
    v=[x for x in v if x is not None]; return min(v) if v else None
print("Y0=%.3f"%Y0)
for kmin,lab in [(15,"M=30"),(22,"M=44"),(30,"M=60")]:
  for k0 in [36,40,44,48,56,64,72,100]:
    q=dQ(k0,kmin); s1=dS(k0,kmin,0.05,0.5); s2=dS(k0,kmin,0.1,0.5); s3=dS(k0,kmin,0.2,0.5)
    d=mn(q,s1); dw=mn(q,s3)
    row=f"{lab} k0={k0}: dQ={q} dS(.05)={s1} dS(.1)={s2} dS(.2)={s3} | d_best={d} d_worst={dw}"
    print(row)
    for dd,tag in [(d,"best"),(dw,"worst")]:
      if dd is None: continue
      gs=1/(5.76*dd)
      out=[f"  {tag} d={dd:.3g} gB*={gs:.3g}"]
      for gB in [0.1,0.3,1.0]:
        th,B,cap=close(dd,gB)
        if B is None: out.append(f"gB={gB}:FAIL th={th:.2g}")
        else:
          _,B2,cap2=close(dd,gB,Cw=7.5,xb=13)
          out.append(f"gB={gB}:th={th:.2g} B={B:.2g} cap={cap:.2g}/{cap2:.2g} r@1e-10={2*B*1e-10:.2g}/{2*B2*1e-10:.2g}")
      print(" | ".join(out))
