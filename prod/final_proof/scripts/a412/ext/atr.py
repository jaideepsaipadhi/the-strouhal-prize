exec(open('tneum.py').read().split("rng=np.random")[0])
rng=np.random.default_rng(2); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(15): u=Wt*FA.solve(Wi*v); u=Wi*FAh.solve(Wt*u); s=np.linalg.norm(u); v=u/s
print('||A_tr,h^-1||_W ~ %.1f'%np.sqrt(s))
# also free
U=1.0; A00=(1j*k*Om*sp.identity(N)+U*Dx-nu*Lap+sp.diags(sponge.ravel())).tocsc(); F0=spl.splu(A00); F0h=spl.splu(A00.conj().T.tocsc())
for it in range(15): u=Wt*F0.solve(Wi*v); u=Wi*F0h.solve(Wt*u); s=np.linalg.norm(u); v=u/s
print('||A_free,h^-1||_W ~ %.1f'%np.sqrt(s))
