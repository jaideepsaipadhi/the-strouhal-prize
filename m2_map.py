"""M2: angular modes needed with/without a wake-adapted analytic map θ = φ - a sin φ (dense near θ=0 = wake)."""
import numpy as np
from dns2 import DNS
z=np.load('spin_200_128_40.npz'); d=DNS(200,128,40.,60.,0.01)
wh=z['wh']; mask=d.r<=15; C=wh[mask]                  # rfft coeffs (Nr_sel, 65), dealiased m<=42
m=np.arange(C.shape[1])
def evalc(th):     # real field at angles th from coefficients
    E=np.exp(1j*np.outer(m,th)); f=2*np.real(C@E)-np.real(C[:,:1])  # c0 counted once
    return f
def spectrum(a,Nphi=1024):
    phi=2*np.pi*np.arange(Nphi)/Nphi; th=phi-a*np.sin(phi)
    f=evalc(th); c=np.abs(np.fft.rfft(f,axis=1))/Nphi
    tail=np.sqrt(np.cumsum((c**2)[:,::-1],axis=1)[:,::-1]).max(0)   # max over r of tail norm from mode j on
    return tail/tail[0]
for a in [0.0,0.3,0.5,0.6,0.7,0.8]:
    t=spectrum(a); need={tol:int(np.argmax(t<tol)) for tol in (1e-4,1e-6,1e-8)}
    print('a=',a,' modes needed for rel tail 1e-4/1e-6/1e-8:',need)
