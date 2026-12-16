a=np.array([1j*k*c_[K+k] for k in range(-K,K+1)]);d=rk(R.red(gc.pack_x(a,0.0,S)),KS);d/=h1(d)
Jd=rk(R.Jv(yv,d),KS);print('|J dtheta|_H1 / |dtheta| = %.3e'%h1(Jd),' typical |J u| for random u:',flush=True)
u=rk(np.random.default_rng(2).standard_normal(R.N),KS);u/=h1(u);print('  %.3e'%h1(rk(R.Jv(yv,u),KS)))
print('|(I-PJ) dtheta| %.3e'%h1(rk(d-R.pc_apply(Jd),KS)),flush=True)
