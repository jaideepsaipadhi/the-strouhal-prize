#!/usr/bin/env python3
"""122 / hke: wake sup-norms on r>=R_w and the high-k Neumann row
   Row(k) <= 2*C(k)*w_hat + 2*Wmax*C_far(k),  w_hat = sum_j (1+|j|) sup_{r>=R_w}|w_j|.
FLOAT / IND.  Base flow ASSUMED (Oseen wake F=1.36; oscillating model of 106)."""
import numpy as np, json
nu=2/65; Om=0.436271; F=1.36; A=F/np.sqrt(4*np.pi*nu)
ker=json.load(open(__file__.replace('hke_wake.py','hke_kernel.json')))
cstar=[(d['k'],float(d['sqrt_nukOm_C']),float(d['C_far'])) for d in ker]
def w0(x1,x2):
    r=np.hypot(x1,x2); d=np.where(x1>0,A/np.sqrt(np.maximum(x1,1e-9))*np.exp(-x2**2/(4*nu*np.maximum(x1,1e-9))),0.)
    u1=-d+F*x1/(2*np.pi*r**2); u2=np.where(x1>0,-(x2/(2*np.maximum(x1,1e-9)))*d,0.)+F*x2/(2*np.pi*r**2)
    return np.hypot(u1,u2), np.sqrt((1+r)*(1+r-x1))
def sup_w0(R):
    best=0;bw=0
    for rr in R*np.exp(np.linspace(0,np.log(1e5/R),600)):
        th=np.concatenate([np.linspace(-0.5,0.5,4001),np.linspace(-np.pi,np.pi,721)])
        m,Wv=w0(rr*np.cos(th),rr*np.sin(th)); best=max(best,m.max()); bw=max(bw,(m*Wv).max())
    return best,bw
out={}
cinf=min(c for k,c,_ in cstar if k>=64)   # c*(k) is decreasing for k>=64 (IND); use c*(k0) for k>=k0
for R in [100,300,1000]:
    s0,W0=sup_w0(R)
    osc=0.4*np.sqrt(10/R)                    # 106 model |U_j|<=0.4*0.3^{j-1}sqrt(10/R)
    s_osc=2*osc*sum((1+j)*0.3**(j-1) for j in range(1,60))
    s_osc_sharp=2*osc*sum(0.3**(j-1)*(1+j/(1+64/2)) for j in range(1,60))  # output-weight ratio (1+|k|)/(1+|k-j|)<=1+|j|/(1+k/2), k>=64, |j|<=k/2 (|w_j|, |j|>k/2: x-bar decay, negligible)
    for lab,wh in [('steady only',s0),('steady+106 osc',s0+s_osc),('steady+106 osc sharpW',s0+s_osc_sharp)]:
        # k1: smallest tabulated-regime k with 2*c*(k0)/sqrt(nu k Om)*wh + 2*W0*Cfar <= 1/2, c* at k0=64 (conservative)
        c64=[c for k,c,_ in cstar if k==64][0]; cf=max(cf for k,_,cf in cstar if k>=64)
        need=(0.5-2*W0*cf)
        k1=(2*c64*wh/need)**2/(nu*Om)
        # refine with c*(k) at the tabulated k: first tabulated-k0 with k>=k0 bound valid
        k1r=None
        for k0,c0,_ in sorted(cstar):
            if k0<64: continue
            kk=(2*c0*wh/need)**2/(nu*Om)
            if kk>=k0: k1r=kk if k1r is None else min(k1r,kk)
        rows={k:2*c/np.sqrt(nu*k*Om)*wh+2*W0*cf_ for k,c,cf_ in cstar}
        out[f'R{R} {lab}']=dict(sup_w0=s0,sup_Ww0=W0,w_hat=wh,k1_c64=k1,k1_refined=k1r,rows=rows)
        print(f'R_w={R:5d} {lab:22s} sup|w0|={s0:.4f} supW|w0|={W0:.3f} w_hat={wh:.4f}  k1(c*64)={k1:8.0f}  k1(refined)={k1r:8.0f}  Row: '+' '.join(f'{k}:{v:.2f}' for k,v in rows.items()))
json.dump(out,open(__file__.replace('.py','.json'),'w'),indent=1)
