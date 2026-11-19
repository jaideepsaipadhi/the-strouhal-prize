import os, sys, numpy as np
src = open('couple.py').read(); a = src.index('def w_psi('); b = src.index('cl = gb.closure_for'); nu = 0.04
def mk(wf, x0):
    g = dict(np=np, os=os, nu=nu, X0W=x0, Wd2=np.load(wf)); exec(src[a:b], g); return g['w_psi']
A = mk('/tmp/q3/w.npz', 40.0); B = mk('/tmp/cpT/w.npz', 60.0)
for x in (65, 75, 85, 95):
    y = np.linspace(-4, 4, 41) * np.sqrt(nu * x); xs = np.full_like(y, x)
    for k in (0, 1):
        p, q = A(k, xs, y, 'om'), B(k, xs, y, 'om'); print('x=%d k=%d  |W40-W60| %.2e  rel %.2e' % (x, k, abs(p - q).max(), abs(p - q).max() / abs(q).max()))
print('--- angular content of W vorticity on r = x (gal M = 48)')
for r in (65, 95):
    N = 4096; th = 2*np.pi*np.arange(N)/N; th = np.where(th > np.pi, th - 2*np.pi, th)
    x = r*np.cos(th); y = r*np.sin(th); m = (x > 50) & (np.abs(y) < 8*np.sqrt(nu*np.maximum(x, 1)))
    for k in (0, 1):
        f = np.zeros(N, complex); f[m] = B(k, x[m], y[m], 'om'); c = np.abs(np.fft.fft(f))/N
        mm = np.abs(np.fft.fftfreq(N, 1/N)); tot = np.sqrt((c**2).sum())
        print('r=%d k=%d  tail |m|>48: %.1f%%   |m|>32: %.1f%%   |m|>150: %.2f%%' % (r, k, *(100*np.sqrt((c[mm > M]**2).sum())/tot for M in (48, 32, 150))))
