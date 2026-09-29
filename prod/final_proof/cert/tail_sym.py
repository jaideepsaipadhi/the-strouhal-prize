import pickle, sympy as sp
o = pickle.load(open('kern_sym2.pkl', 'rb'))
r, sig, q, S, th0, th1 = sp.symbols('r sigma q S th0 th1', positive=True); sn = sp.Symbol('sn', real=True)
tau, w = sp.symbols('tau w', positive=True)
a = sp.Rational(65, 4)
W2 = (1 + 1/tau**2)*(1 + w**2/a)
rp = sp.Symbol('rp', positive=True)
sub = {r: 1/tau**2, sig: w*tau/sp.sqrt(2*a), S: sp.sqrt(sp.pi/(2*a))*tau, sn: tau*w*sp.sqrt(2/a)*rp}
G = []
for e in o['g']:
    x = sp.expand(sp.expand(e.subs(sub))*W2)
    pw = {t.as_powers_dict().get(tau, 0) for t in sp.Add.make_args(x)}
    print('g-comp terms', len(sp.Add.make_args(x)), 'tau powers', sorted(pw)[:4], '...', 'min', min(pw))
    G.append(x)
pickle.dump(G, open('tail_g.pkl', 'wb'))
