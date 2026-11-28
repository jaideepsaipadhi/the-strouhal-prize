exec(open('gain.py').read().split("nr=lambda")[0])
YS=np.load('/tmp/phallS.npy')
oo=np.argsort(rq); last=oo[-16:]; x=rq[last]; a,b=x.min(),x.max(); c=(a+b)/2; hw=(b-a)/2+1e-9; V=np.polynomial.legendre.legvander((x-c)/hw,15)
dl=lambda F: np.polynomial.legendre.Legendre(np.linalg.solve(V,F)).deriv()((RO-c)/hw)/hw
for n in (0,10,41):
  st=YS[n]; P0_,P1_,w_=profiles(st); w0=np.real(w_[:,0]); GR=2*np.pi*RO*np.real(-dl((Bd[0]@st)[last,0]))
  rg=np.linspace(rq.min(),RO,4000); om_g=np.interp(rg,rq[o_],w0[o_]); cum=np.r_[0,np.cumsum(0.5*(om_g[1:]*rg[1:]+om_g[:-1]*rg[:-1])*np.diff(rg))]
  ut_=(GR-2*np.pi*(cum[-1]-cum))/(2*np.pi*rg); ut_true=np.interp(rg,rq[o_],np.real(-P1_[o_,0]))
  print(n,'psi0(R) exact',np.real(st[piv[0],0])*v0p,' identity',-np.trapezoid(ut_,rg),' max|ut-ut_true|',abs(ut_-ut_true).max(), ' rqmin',rq.min(), 'Gamma(rmin)',GR-2*np.pi*cum[-1])
