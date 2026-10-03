exec(open('herm.py').read().split("for r in")[0])
r=300; eta=th*np.sqrt(r/nu); g=lambda s: np.exp(-s**2/4)
pot=0.3*np.cos(th)+0.1*np.sin(2*th)
for name,w in {'skewed (has 1.4x narrower piece)':g(eta)*(1+0.3*np.tanh(eta))+0.2*g(1.4*(eta-0.7)),'sech^2':1/np.cosh(eta/1.5)**2}.items():
    f=w+pot
    print(name," ".join(f"s{s}/n{n}:{fit(np.hstack([fourier(8),herm(eta/s,n)]),f):.0e}" for s in (0.75,0.6) for n in (20,40,60)))
