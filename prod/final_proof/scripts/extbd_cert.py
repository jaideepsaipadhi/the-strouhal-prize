# 08 EXT-BDRY: rigorous (interval, outward-padded float64) bound of the overlap constants C_v, C_q.
#   Q_v(x) = W(x)[ (1+nu/rho1) I0 + nu (I0(rho1)+I0(rho2)) + 2 nu I1 + IN ],  Q_q(x) = W(x) I0,
#   I_K = (2/delta) int_{rho1}^{rho2} oint_rho Phi_K(x-y) / W(y) ds drho,  I_K(rho) = oint_rho Phi_K/W(y) ds,
#   sup over |x| in [100, RT]; the tail |x| >= RT is in extbd_tail.py.
import numpy as np, heapq, math, time, sys
nu=2/65; a=1/(2*nu); rho1,rho2=98.,99.; delta=2.; RT=1e6
SQ2=math.sqrt(2); PI=math.pi; SMAX=1/(2*a); FMAX=(2*a*math.e)**-0.5
def cos_iv(lo,hi):   # interval cos over [lo,hi] (vectorised, hi-lo<2pi)
    c1,c2=np.cos(lo),np.cos(hi); mn=np.minimum(c1,c2); mx=np.maximum(c1,c2)
    k=np.ceil(lo/(2*PI)); mx=np.where(2*PI*k<=hi,1.,mx)
    k=np.ceil((lo-PI)/(2*PI)); mn=np.where(2*PI*k+PI<=hi,-1.,mn); return mn-1e-15,mx+1e-15
def sin_iv(lo,hi): return cos_iv(lo-PI/2,hi-PI/2)
def mul_iv(a0,a1,b0,b1):
    p=np.stack([a0*b0,a0*b1,a1*b0,a1*b1]); return p.min(0),p.max(0)
def sq_lo(l,h): return np.where((l<=0)&(h>=0),0.,np.minimum(l*l,h*h))
def sq_hi(l,h): return np.maximum(l*l,h*h)
def Fs(slo,shi):  # max of sqrt(s)e^{-as} on [slo,shi]
    v=np.where(shi<=SMAX,np.sqrt(np.maximum(shi,0))*np.exp(-a*shi),FMAX)
    return np.where(slo>=SMAX,np.sqrt(slo)*np.exp(-a*slo),v)
def kernels(x1l,x1h,x2l,x2h,pl,ph,fl,fh):
    cl,ch=cos_iv(fl,fh); sl,sh=sin_iv(fl,fh)
    y1l,y1h=mul_iv(pl,ph,cl,ch); y2l,y2h=mul_iv(pl,ph,sl,sh)
    z1l,z1h=x1l-y1h,x1h-y1l; z2l,z2h=x2l-y2h,x2h-y2l
    rlo=np.sqrt(sq_lo(z1l,z1h)+sq_lo(z2l,z2h)); rhi=np.sqrt(sq_hi(z1l,z1h)+sq_hi(z2l,z2h))
    rlo=np.maximum(rlo, 1.0)*(1-1e-13)          # |z| >= |x|-|y| >= 100-99 = 1
    den=rhi+z1h
    s2=np.where(den>0, sq_lo(z2l,z2h)/np.where(den>0,den,1.), 0.)
    slo=np.maximum(np.maximum(rlo-z1h, s2),0.) - 1e-12*(1+rhi); slo=np.maximum(slo,0.)
    shi=rhi-z1l+1e-12*(1+rhi)
    E0b=np.sqrt(PI/(2*a*rlo))
    P0=(np.exp(-a*slo)*E0b*(a/PI+SQ2/(4*PI*rlo))
        +(SQ2*a/(2*PI))*E0b*np.sqrt(2/rlo)*np.sqrt(1+3/(8*a*rlo))*Fs(slo,shi)
        +SQ2/(2*PI*rlo))
    P1=8.40/((1+rlo)*(1+slo)); PN=1/(2*PI*rlo)
    Wy2=(1+pl)*(1+pl*(1-ch)); iWy=1/np.sqrt(Wy2)
    return P0*iWy,P1*iWy,PN*iWy
def partition(xc1,xc2,rho):
    ph=np.linspace(-PI,PI,40001); d=np.hypot(xc1-rho*np.cos(ph),xc2-rho*np.sin(ph))
    w=np.minimum(np.minimum(0.25*d,0.35*np.sqrt(d/a)+0.02*d),3.0)/rho
    lam=1/w; L=np.concatenate([[0],np.cumsum(0.5*(lam[1:]+lam[:-1])*np.diff(ph))])
    n=int(np.ceil(L[-1])); e=np.interp(np.linspace(0,L[-1],n+1),L,ph); e[0]=-PI; e[-1]=PI; return e
NRC=4
def box_bound(Ra,Rb,ta,tb,ret=False):
    ct0,ct1=cos_iv(np.array(ta),np.array(tb)); st0,st1=sin_iv(np.array(ta),np.array(tb))
    x1l,x1h=mul_iv(Ra,Rb,ct0,ct1); x2l,x2h=mul_iv(Ra,Rb,st0,st1)
    Rm=0.5*(Ra+Rb); tm=0.5*(ta+tb); e=partition(Rm*math.cos(tm),Rm*math.sin(tm),98.5)
    fl,fh=e[:-1],e[1:]; df=fh-fl
    I=np.zeros(3)
    rb=np.linspace(rho1,rho2,NRC+1)
    for k in range(NRC):
        pl,ph=rb[k],rb[k+1]; K=kernels(x1l,x1h,x2l,x2h,pl,ph,fl,fh)
        meas=(2/delta)*(ph*ph-pl*pl)/2*df
        for j in range(3): I[j]+=np.sum(K[j]*meas)
    Ic=0.
    for p in (rho1,rho2):
        K=kernels(x1l,x1h,x2l,x2h,p,p,fl,fh); Ic+=np.sum(K[0]*p*df)
    Wx=math.sqrt((1+Rb)*(1+Rb*(1-math.cos(tb))))
    Qv=Wx*((1+nu/rho1)*I[0]+nu*Ic+2*nu*I[1]+I[2]); Qq=Wx*I[0]
    pad=1+1e-9
    if ret: return Qv*pad,Qq*pad,Wx*I*pad,Wx*Ic*pad
    return Qv*pad,Qq*pad
if __name__=="__main__":
    Tv=float(sys.argv[1]); Tq=float(sys.argv[2]); t0=time.time()
    Re=[100.,100.25,100.5,101,102,104,108,116,132,164,228,356,612,1124,2148,4196,8292,16484,32868,65636,131172,262244,524388,RT]
    boxes=[(Re[i],Re[i+1],j*PI/64,(j+1)*PI/64) for i in range(len(Re)-1) for j in range(64)]
    done=0; worst=[0,0]; nev=0; wbox=[None,None]
    while boxes:
        Ra,Rb,ta,tb=boxes.pop(); qv,qq=box_bound(Ra,Rb,ta,tb); nev+=1
        if qv<=Tv and qq<=Tq:
            done+=1
            if qv>worst[0]: worst[0]=qv; wbox[0]=(Ra,Rb,ta,tb)
            if qq>worst[1]: worst[1]=qq; wbox[1]=(Ra,Rb,ta,tb)
            continue
        if (Rb-Ra) > Rb*(tb-ta) and (Rb-Ra)>1e-4:
            Rm=math.sqrt(Ra*Rb) if Rb/Ra>1.5 else 0.5*(Ra+Rb); boxes+=[(Ra,Rm,ta,tb),(Rm,Rb,ta,tb)]
        elif tb-ta>1e-9:
            tm=0.5*(ta+tb); boxes+=[(Ra,Rb,ta,tm),(Ra,Rb,tm,tb)]
        else: print("UNRESOLVED",Ra,Rb,ta,tb,qv,qq); sys.exit(1)
        if nev%2000==0: print(nev,len(boxes),worst,round(time.time()-t0),flush=True)
    print("CERTIFIED: boxes",done,"evals",nev,"max Qv",worst[0],"max Qq",worst[1],"time",round(time.time()-t0)); print(wbox)
