# psirn: scalar evaluation only (<1 s). Term (c) in the grad-psi (X-trace) norm.
import numpy as np, importlib.util
spec=importlib.util.spec_from_file_location("e","extb_numbers.py"); 
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    e=importlib.util.module_from_spec(spec); spec.loader.exec_module(e)
nu=0.04; D=1.4
a=D**2/(4*np.pi)*np.sqrt(2*np.pi/nu)          # Q_nl(x)=a x^{-1/2}
def Lg(R): return 2+np.log(np.sqrt(R)/(2*np.sqrt(nu)))
def c_grad(R): return a/(4*np.pi)*R**-1.5*Lg(R)                  # sup |grad dpsi| on r=R
def c_W(R): return np.sqrt((1+R)*(1+2*R))*c_grad(R)             # W-weighted (X trace)
def c_modQ(R): return a/(6*np.pi)*R**-0.5                       # psi mod Q: m=1 coefficient
def A(R): return e.a2(R,1)
def B(R,amp): return e.b3(R,amp)
print("a=",a)
for R in [100,400,1000,2000,4000,1e4,3e4,1e5]:
    print(f"R={R:8.0f} modQ={c_modQ(R):.2e} grad={c_grad(R):.2e} Wgrad={c_W(R):.2e} (a)={A(R):.2e} (b)0.37={B(R,0.37):.2e}")
Rs=np.logspace(2,7,20001)
for name,cf in [("grad",c_grad),("Wgrad",c_W),("modQ",c_modQ)]:
    for amp in (0.185,0.37):
        tot=A(Rs)+B(Rs,amp)+cf(Rs)
        for tol in (5e-6,5.6e-7):
            ok=Rs[tot<=tol]; print(name,amp,tol,"R_min=%.0f"%ok[0] if len(ok) else "none")
