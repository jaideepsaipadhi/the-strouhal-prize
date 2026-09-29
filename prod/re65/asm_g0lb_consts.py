# asm_g0lb: seconds-long floating checks (NOT interval). B(x)=(2pi)^-1 int W^-3(y)/|x-y| dy on the wake axis.
import numpy as np
nu,Om=0.04,0.3825
def W(y1,y2):
    r=np.hypot(y1,y2); s=r-y1; return np.sqrt(1+r)*np.sqrt(1+s)
def B(X,n=1600):
    # polar about x=(X,0): rho log-spaced, full angle
    rho=np.logspace(-4,6,n); th=np.linspace(0,2*np.pi,721)[:-1]
    R,T=np.meshgrid(rho,th,indexing='ij')
    y1=X+R*np.cos(T); y2=R*np.sin(T)
    f=W(y1,y2)**-3  # * rho drho dth / rho
    inner=f.mean(axis=1)*2*np.pi
    return np.trapezoid(inner*rho,np.log(rho))/(2*np.pi)
for X in [50,100,200,400]:
    b=B(X); print(f"X={X}: B={b:.4e}  W(X,0)*B={np.sqrt(1+X)*b:.4f}")
c1=nu*Om**2; print("c1~nu Om^2=",c1,"1/c1=",1/c1)
F=1.4
for R in [200,1e3,1.7e4]:
    A0=F/(2*np.sqrt(np.pi*nu*R)); print(f"R={R}: A0={A0:.4f}  Doppler A0/(nu Om)={A0/(nu*Om):.2f}  lateral-loss version (sigma_p=sigma_w): ", end="")
    sw=np.sqrt(2*nu*R); ceff=nu*(Om**2+1/(4*sw**2)); print(f"{A0*Om/ceff/np.sqrt(2):.2f}")
print("R* for A0/(nu Om)=1:", (F/(2*nu*Om))**2/(np.pi*nu))
