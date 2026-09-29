import numpy as np, sys
from dns2 import DNS
z=np.load('spin_200_384_40.npz'); d=DNS(200,384,40.,60.,0.01)
Rn=float(sys.argv[1]); C=z['wh'][(d.r<=Rn)][:, :128]; m=np.arange(128)
def spectrum(a,Nphi=1024):
    phi=2*np.pi*np.arange(Nphi)/Nphi; th=phi-a*np.sin(phi)
    E=np.exp(1j*np.outer(m,th)); f=2*np.real(C@E)-np.real(C[:,:1])
    c=np.abs(np.fft.rfft(f,axis=1))/Nphi
    tail=np.sqrt(np.cumsum((c**2)[:,::-1],axis=1)[:,::-1]).max(0); return tail/tail[0]
for a in [0.0,0.3,0.5,0.7,0.8,0.9]:
    t=spectrum(a); print('Rn',Rn,'a=',a,' modes for rel tail 1e-4/1e-6/1e-8:',[int(np.argmax(t<tol)) if (t<tol).any() else '>511' for tol in (1e-4,1e-6,1e-8)],flush=True)
