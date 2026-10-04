#!/usr/bin/env python3
"""122 / hke: per-k flux-inverse constant of the whole-plane Oseen resolvent about e1,
   C(k) := sup_x W(x)|grad E_lam * G|(x) / sup W^2|G|,  lam = i k Om,
bounded by  C(k) <= C_near(k) + C_far(k):
   C_near = int_{|z|<rho} |grad E_lam|_F W(z) dz          (FFT kernel, core r<r0 analytic),
   C_far  = T(k) * S(rho),  T(k) = sup_{|z|>=rho} |z|^3 |grad E_lam|_F (x1.5 margin),
            S(rho) = sup_{|x|>=R1} W(x) int_{|z|>=rho} |z|^-3 W(x-z)^-2 dz.
FLOAT / IND.  Usage: python3 hke_kernel.py [k ...]"""
import numpy as np, sys, json
nu = 2/65; a = 1/(2*nu); Om = 0.436271
c0M = 0.2034   # 12: sup nu|z| M  (Stokeslet-limit majorant of |grad E|)
def W(x1, x2):
    r = np.hypot(x1, x2); return np.sqrt((1+r)*(1+r-x1))
def kernel_stats(k, N=2048):
    lam = 1j*k*Om
    q = np.sqrt(a*a + lam/nu); kap = q.real - a
    delta = np.sqrt(nu/(k*Om))
    L = max(40/kap, 60*delta); h = L/N
    f = 2*np.pi*np.fft.fftfreq(N, d=h)
    X1, X2 = np.meshgrid(f, f, indexing='ij')
    xi2 = X1**2 + X2**2; xi2[0,0] = 1.0
    D = lam + 1j*X1 + nu*xi2
    filt = np.exp(-(np.sqrt(xi2)/(0.35*np.pi/h))**2)   # mollifier: kills square-truncation ringing; affects r<~3h only
    xs = (np.arange(N) - N//2)*h
    Z1, Z2 = np.meshgrid(xs, xs, indexing='ij'); R = np.hypot(Z1, Z2)
    xi = (X1, X2); F2 = np.zeros((N,N))
    for (i,l,mult) in [(0,0,1),(0,1,2),(1,1,1)]:
        P = (1.0 if i==l else 0.0) - xi[i]*xi[l]/xi2
        P[0,0] = 0.0
        for m in (0,1):
            sym = filt*1j*xi[m]*P/D
            ker = np.fft.fftshift(np.fft.ifft2(sym))/h**2
            F2 += mult*np.abs(ker)**2
    G = np.sqrt(F2)
    r0 = 12*h; rho = L/2 - 2*h
    near = (R >= r0) & (R < rho)
    Wz = W(Z1, Z2)
    Cn = (G*Wz)[near].sum()*h*h + 2*np.pi*c0M*r0/nu*W(r0,0)  # core: |gradE|<=c0M/(nu r)
    Cn_noW = G[near].sum()*h*h + 2*np.pi*c0M*r0/nu
    band = (R >= L/4) & (R < rho)
    T = (R**3*G)[band].max()
    return dict(C_near_noW=Cn_noW, k=k, kappa=kap, delta=delta, L=L, h=h, rho=rho, C_near=Cn, T=T,
                T_pred=None, core=2*np.pi*c0M*r0/nu*W(r0,0))
def S_far(rho, R1=100.0, n=400):
    # sup over sample x (|x|>=R1) of W(x) int_{|z|>=rho} |z|^-3 W(x-z)^-2 dz, polar quadrature
    best = 0; arg = None
    tt = np.linspace(0, 2*np.pi, 721)[:-1]; dth = tt[1]-tt[0]
    u = np.linspace(np.log(rho), np.log(1e7), n); du = u[1]-u[0]; rr = np.exp(u)
    RR, TT = np.meshgrid(rr, tt, indexing='ij')
    for Xr in [100,150,300,1e3,1e4,1e5]:
        for th in np.linspace(0, np.pi, 25):
            x1, x2 = Xr*np.cos(th), Xr*np.sin(th)
            y1 = x1 - RR*np.cos(TT); y2 = x2 - RR*np.sin(TT)
            integ = RR**-3/W(y1,y2)**2*RR*RR   # dz = r dr dth, dr = r du
            val = W(x1,x2)*integ.sum()*du*dth
            if val > best: best, arg = val, (Xr, th)
    return best, arg
if __name__ == '__main__':
    ks = [int(s) for s in sys.argv[1:]] or [32,64,100,150,200,290,400,600]
    out = []
    for k in ks:
        st = kernel_stats(k); st['S'], st['S_arg'] = S_far(st['rho'])
        st['C_far'] = 1.5*st['T']*st['S']; st['C'] = st['C_near'] + st['C_far']
        st['sqrt_nukOm_C'] = st['C']*np.sqrt(nu*k*Om)
        print({kk:(round(v,5) if isinstance(v,float) else v) for kk,v in st.items()}, flush=True)
        out.append(st)
    json.dump(out, open(__file__.replace('.py','.json'),'w'), default=str, indent=1)
