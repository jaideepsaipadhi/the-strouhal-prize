# mid_bmir_consts.py: floating closed-form eval of the mid_bmir_MIRROR.md constants (<1 s). Not interval.
import numpy as np
nu, Om = 0.04, 0.38249
Ls = np.logspace(-3, 1.5, 4000)
print("R |k| tau  s=sqrt(2g/(tau nu))  C_w0=s  C_w1=1/nu  C_psi  | K_w: G0coef G1coef L* | K_psi: G0coef G1coef L*")
for R in (25.0, 100.0):
    for k in range(29, 36):
        t = k*Om; g = 1 + 1/(2*nu*t); s = np.sqrt(2*g/(t*nu)); Cp = (2+s)/t
        l0 = np.sqrt(R*Ls/3 + Ls**2/12); l1 = np.sqrt(R/Ls + 0.5); l2 = np.sqrt(Ls/(3*R))
        Kw0 = t*s*l0 + (2+s)*l1; i = Kw0.argmin()
        Kp0 = Cp*l1 + s*l0; j = Kp0.argmin()
        print(f"{R:5.0f} {k:3d} {t:6.3f} {s:7.4f} {1/nu:5.1f} {Cp:7.4f} | {Kw0[i]:8.2f} {(2+s)*l2[i]:7.4f} {Ls[i]:6.3f} | {Kp0[j]:7.3f} {Cp*l2[j]:7.4f} {Ls[j]:6.3f}")
