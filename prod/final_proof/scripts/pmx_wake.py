# 105_PARAMETRIX -- INDICATIVE float: size of the wake-perturbation term of Z0 at k=0,
#   Theta(x0) = W(x0) * int_{|y|>=R1} |gradE_0(x0-y)|_F * 2|V(y)| / W(y) dy     (flux-form, weight-localised bound)
# with the Oseen far-wake model |V(y)| = F/sqrt(4 pi nu y1) exp(-y2^2/(4 nu y1)) [y1>0] + F/(2 pi |y|), F = C_d = 1.4.
# Also Theta_crude = 2*sup W|V| * C_true (the un-localised product bound).  Usage: python3 pmx_wake.py
import numpy as np, sys, time
sys.argv=[sys.argv[0],'none']
exec(open(__file__.replace('pmx_wake.py','norma1_kernels.py')).read().split("# ---- symbolic")[0])
src=open(__file__.replace('pmx_wake.py','norma1_kernels.py')).read()
exec("# ---- symbolic"+src.split("# ---- symbolic")[1].split("def part_check")[0])
F=1.4
def Vmod(y1,y2):
    r=np.hypot(y1,y2); v=F/(2*np.pi*np.maximum(r,1e-9))
    wk=np.where(y1>0, F/np.sqrt(4*np.pi*nu*np.maximum(y1,1e-9))*np.exp(-y2**2/(4*nu*np.maximum(y1,1e-9))),0.0)
    return v+wk
def Wf(z1,z2): return np.sqrt(W2(z1,z2))
def theta(x0,y0,R1,nr=46,nth=240):
    rs=np.geomspace(1e-3,3e4,nr+1); rm=np.sqrt(rs[:-1]*rs[1:]); dr=np.diff(rs)
    tot=0.0
    for ri,d in zip(rm,dr):
        # angles clustered at 0 and pi, width ~ sqrt(4 nu max(r,1))/r
        w=min(np.pi,4*np.sqrt(4*nu*max(ri,1.0)+1e-12)/ri+np.sqrt(4*nu*max(x0,1))/max(ri,1e-3))
        base=np.linspace(-np.pi,np.pi,nth,endpoint=False)
        cl=np.concatenate([np.linspace(-w,w,60),np.pi+np.linspace(-w,w,60)])
        th=np.sort(np.mod(np.concatenate([base,cl])+np.pi,2*np.pi)-np.pi)
        dth=np.diff(np.concatenate([th,[th[0]+2*np.pi]])); dth=0.5*(dth+np.roll(dth,1))
        z1=ri*np.cos(th); z2=ri*np.sin(th); y1=x0-z1; y2=y0-z2
        mask=np.hypot(y1,y2)>=R1
        if not mask.any(): continue
        g=np.array([gradE_lam(a,b,0.0,majorant=False) for a,b in zip(z1[mask],z2[mask])])
        gn=np.sqrt((np.abs(g)**2).sum(1))
        tot+=(gn*2*Vmod(y1[mask],y2[mask])/Wf(y1[mask],y2[mask])*ri*d*dth[mask]).sum()
    return Wf(x0,y0)*tot
if __name__=="__main__":
    t0=time.time()
    for R1 in [100.0]:
        for (x0,y0) in [(100,0),(300,0),(1000,0),(3000,0),(0,150),(-150,0),(300,20)]:
            print(f"R1={R1} x0=({x0},{y0}) Theta={theta(x0,y0,R1):.3f}  t={time.time()-t0:.0f}s",flush=True)
    ys=np.linspace(-60,60,241); 
    for x in [100,1000,1e4]:
        print("sup W|V| on x=",x, (Wf(x,ys)*Vmod(x,ys)).max())
