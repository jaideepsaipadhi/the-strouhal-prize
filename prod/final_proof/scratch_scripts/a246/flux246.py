"""flux246.py (IND): slice flux F(x) = int (1-U_x) dy on the stand-in mean flow, |y| <= sqrt(RMAX^2-x^2)."""
import numpy as np, sys
from scipy.interpolate import RegularGridInterpolator
z = np.load(sys.argv[1]); xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.real(np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1)); dxi = lambda F: np.gradient(F, xi, axis=0, edge_order=2)
P0 = z['PS0']; ux = (dth(P0)/r)*np.cos(T) + (dxi(P0)/r)*np.sin(T)
the = np.concatenate([[th[-1]-2*np.pi], th, [th[0]+2*np.pi]]); I = RegularGridInterpolator((xi, the), np.concatenate([ux[:, -1:], ux, ux[:, :1]], 1))
for X in [float(t) for t in sys.argv[2:]]:
    Y = min(np.sqrt(99.**2 - X**2), float(__import__("os").environ.get("YC","1e9"))); ys = np.linspace(-Y, Y, 4001); R = np.hypot(X, ys); Tq = np.mod(np.arctan2(ys, X) - the[0], 2*np.pi) + the[0]
    u = I(np.stack([np.log(R), Tq], -1)); print('x=%5.1f  F=%.4f  (|y|<=%.1f)' % (X, np.trapezoid(1-u, ys), Y))
