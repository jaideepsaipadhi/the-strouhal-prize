# mid_k0Fxs_cert.py -- certified-grid (float, non-directed rounding; see SUPX §5) sup of T_A, nu*T_B over R<=r<=R+L
# usage: python3 mid_k0Fxs_cert.py K C [RMAXOFF] [THLO THHI RLO RHI]   (K=1 or 2; C=1 -> T_A, C=0 -> T_B)
# Lemma Q' (SUPX §3):  for x' in a cell of centre xc and radius ex,
#   T(x') <= sum_j ell_j [ Ht(xc-y_j) + (ex+ey_j) * Gt_j ],  Gt_j = sup_{|z-(xc-y_j)|<=ex+ey_j} |grad Ht(z)|
# with Ht the explicit elementary majorant integrand, Gt from the monotone enclosure of §3.
import numpy as np, sys, time
nu=0.04; a=1/(2*nu); Om=0.38249; R=200.0; Rb=R-1.0
K=int(sys.argv[1]); C=int(sys.argv[2])
Lfar=float(sys.argv[3]) if len(sys.argv)>3 else (1000.0 if K==1 else 500.0)
box=[float(v) for v in sys.argv[4:8]] if len(sys.argv)>=8 else [0.0,np.pi,R,R+Lfar]
kap=K*Om; beta=np.sqrt(a*a+1j*kap/nu); b=beta.real; dl=b-a; kp=abs(beta-a); B=abs(beta)
C0=np.sqrt(np.pi/(2*b))/(2*np.pi*nu); cn=C*nu
TARGET=20.5 if C==1 else 0.70/nu
def terms(rl,s,du):
    # returns (sum T_i, sum |d_rho T_i| , sum s*|d_d T_i|) evaluated at worst-case (rl small, s,du large): all monotone
    q=1/(2*b*rl)
    T=a*q + a*du/rl + kp*(1+q) + B*s*(1+q) + cn*((kp+a*s)**2 + a*B*2*q + 2*B/rl*(1+q))
    dR=(a*q + a*du/rl + kp*q + B*(s/2*(1+q)+s*q) + cn*(kp*a*s + a*a*s*s + a*B*2*q + 2*B/rl*(1+q) + 2*B/rl*q))/rl
    dD=(a*s + B*(1+q) + cn*(2*kp*a + 2*a*a*s))/rl
    return T,dR,dD
def pre(rl,ru,dlo,dhi):
    return C0*(1+ru/R)*(1+dhi)*np.exp(-a*dlo-dl*rl)/np.sqrt(rl)
def Hpt(rho,d):
    s=np.sqrt(2*d/rho); T,_,_=terms(rho,s,d); return pre(rho,rho,d,d)*T
def Genc(rho,d,eps,rmin):
    rl=np.maximum(rho-eps,rmin); ru=rho+eps; sq=np.sqrt(d); w=eps/np.sqrt(2*rl)
    dlo=np.maximum(sq-w,0)**2; dhi=(sq+w)**2; s=np.minimum(np.sqrt(2*dhi/rl),2.0)   # |e1-zhat|<=2 always
    T,dR,dD=terms(rl,s,dhi)
    return pre(rl,ru,dlo,dhi)*((dl+1/(2*rl)+1/(R+rl))*T + dR + s*a*T + dD)
N1=4096; M=64; ell1=2*np.pi*Rb/N1; ey1=ell1/2; ell2=ell1/M; ey2=ell2/2
ph1=(np.arange(N1)+0.5)*2*np.pi/N1; off=((np.arange(M)+0.5)/M-0.5)*2*np.pi/N1
def zs(xc1,xc2,ph):
    z1=xc1-Rb*np.cos(ph); z2=xc2-Rb*np.sin(ph); rho=np.hypot(z1,z2); return rho,np.maximum(rho-z1,0)
def cellbound(r0,r1,t0,t1):
    rc=(r0+r1)/2; tc=(t0+t1)/2; ex=np.hypot((r1-r0)/2,r1*(t1-t0)/2)
    rmin=np.sqrt(max(r0*r0-ex*ex,0.0))-Rb     # SUPX §3: every point of every segment has rho >= |x_s|-Rb >= rmin
    if rmin<0.5: return np.inf
    x1=rc*np.cos(tc); x2=rc*np.sin(tc)
    rho,d=zs(x1,x2,ph1)
    e1=ex+ey1; G=Genc(rho,d,e1,rmin); H=Hpt(rho,d); loss=ell1*e1*G
    fine=loss>1e-5*TARGET/N1*50
    tot=np.sum(ell1*(H+e1*G)*(~fine))
    if fine.any():
        ph2=(ph1[fine][:,None]+off[None,:]).ravel(); rho2,d2=zs(x1,x2,ph2)
        e2=ex+ey2; tot+=np.sum(ell2*(Hpt(rho2,d2)+e2*Genc(rho2,d2,e2,rmin)))
    return tot*(1+1e-9)
# adaptive bisection over (r,theta); theta in [0,pi] suffices by reflection symmetry
t0=time.time(); stack=[]
# initial cells (coarse; bisection refines): shells R..R+2 step 0.25, then ratio 1.25; theta-width ~ shell width (>=0.5)
redges=[box[2]]
while redges[-1]<box[3]-1e-12:
    rr=redges[-1]; step=0.25 if rr<R+2 else 0.25*(rr-R)
    redges.append(min(box[3],rr+step))
for i in range(len(redges)-1):
    r0,r1=redges[i],redges[i+1]; nt=int(np.ceil((box[1]-box[0])*r1/max(0.5,(r1-r0))))
    te=np.linspace(box[0],box[1],nt+1)
    for j in range(nt): stack.append((r0,r1,te[j],te[j+1],0))
print('initial cells',len(stack),flush=True)
worst=0; ncell=0; maxdepth=0; fail=[]
while stack:
    r0,r1,a0,a1,dep=stack.pop()
    v=cellbound(r0,r1,a0,a1); ncell+=1
    if v<=TARGET: worst=max(worst,v); continue
    if dep>=14: fail.append((r0,r1,a0,a1,v)); continue
    maxdepth=max(maxdepth,dep+1)
    if (r1-r0)>=r1*(a1-a0): rm=(r0+r1)/2; stack+= [(r0,rm,a0,a1,dep+1),(rm,r1,a0,a1,dep+1)]
    else: am=(a0+a1)/2; stack+= [(r0,r1,a0,am,dep+1),(r0,r1,am,a1,dep+1)]
print(dict(K=K,C=C,box=box,target=TARGET,cells=ncell,maxdepth=maxdepth,worst_accepted=worst,
           worst_scaled=(worst*nu if C==0 else worst),failures=len(fail),first_fail=fail[:3],secs=round(time.time()-t0,1)))
