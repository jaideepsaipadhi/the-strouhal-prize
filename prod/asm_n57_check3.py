# asm_n57: check |grad Phi(z)| <= C_Phi e^{-a d/2}/|z|, C_Phi=4.573 a/pi, a=1/(2nu), d=|z|-z1 (INDICATIVE grid check of a PROVED bound)
import numpy as np
from scipy.special import k0e,k1e
a=12.5
R,T=np.meshgrid(np.logspace(-5,7,800),np.linspace(-np.pi,np.pi,4001))
z=a*R; d=R*(1-np.cos(T)); ed=np.exp(-a*d/2)  # ratio = e^{-ad/2} * r*a*|..|/4.573
rat=ed*z*np.hypot(k0e(z)-k1e(z)*np.cos(T),k1e(z)*np.sin(T))/4.573
print("max ratio",rat.max(), " (true near-0 constant 1/(2 pi nu)/(C_Phi) =",(1/(2*np.pi/25))/(4.573*a/np.pi),")")
