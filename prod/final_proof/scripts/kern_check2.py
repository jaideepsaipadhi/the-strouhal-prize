import pickle, sympy as sp, numpy as np, sys
sys.path.insert(0, '../scripts'); from oseen_cE import gradE
out = pickle.load(open('kern_sym2.pkl', 'rb'))
r, sig, rho, q, S, th0, th1 = sp.symbols('r sigma rho q S th0 th1', positive=True); sn=sp.Symbol('sn',real=True)
a = 65/4
print("exp atoms:", [e.atoms(sp.exp) for e in out['g']][:2])
f = sp.lambdify((r, sig, sn, q, S, th0, th1), [out['g'][i] + out['l'][i] for i in range(6)], 'numpy')
for (R, T) in ((1.0, 0.3), (3.0, 0.05), (50.0, 0.02), (1000.0, 0.004), (20.0, 2.0)):
    s_ = np.sin(T/2); vals = np.array(f(R, s_, np.sin(T), np.exp(-2*a*R*s_**2), np.sqrt(np.pi/(2*a*R)), 0.5, 0.5))
    d1, d2 = gradE(np.array(R*np.cos(T)), np.array(R*np.sin(T)))
    ref = np.array([d1[0], d1[1], d1[3], d2[0], d2[1], d2[3]])
    print(R, T, np.abs(vals - ref).max()/np.abs(ref).max())
