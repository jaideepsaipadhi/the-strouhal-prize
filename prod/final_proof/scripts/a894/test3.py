from space import *
K=10;S=Space(K);cp,Om=orbit(K);cm=np.zeros_like(cp);cm[K]=cp[K];gc.set_phase_ref(S.S,cp);x0=gc.pack_x(cm,Om,S.S)
R0=type('Q',(),dict(C=S.C,K=K,M=S.M,n=S.n,W=S.W))();P=PC(R0,Om,[0])
rng=np.random.default_rng(0);z=np.zeros(S.N,complex);d=S.dims[0];z[:d]=rng.standard_normal(d)+1j*rng.standard_normal(d);z=S.proj(gf.P_S(gf.make_real(S.coef(z)),-1))
f,_=S.J(x0,z);f=f[:d];o=S.o[0]
for nm,A in (('block',P.block(0)),('probed',P.A0[0])):
    e=f-A@z[:d];n=np.array([np.linalg.norm(e[o[j]:o[j+1]]) for j in range(S.n)]);b=np.argsort(-n)[:5];print(nm,np.linalg.norm(e)/np.linalg.norm(f),'worst radial dofs',b,n[b],'f there',[np.linalg.norm(f[o[j]:o[j+1]]) for j in b])
print('trace idx',P.ti)
# where in m
j=int(P.ti[0]);X=np.zeros(S.dims[0],complex);e=f-P.block(0)@z[:d];Y=S.mul(S.T,0,e)[:,j];print('m of misfit at ti0:',[(int(m)-S.M,abs(Y[m])) for m in np.argsort(-abs(Y))[:6]])
print('symmetry of z0:',np.linalg.norm(S.coef(z)[K]-np.conj(S.coef(z)[K][::-1])),' T rank m0 dup:',[S.T[0][q].shape for q in P.ti[:2]])
h=P.block(0)@z[:d];Fm=S.mul(S.V,0,f);Hm=S.mul(S.V,0,h)
D=np.abs(Fm-Hm);i=np.argsort(-D.ravel())[:12]
for q in i:
    m,j=divmod(q,S.n);print('m',m-S.M,'j',j,'gal',Fm[m,j],'block',Hm[m,j])
yraw,_=gc.unpack_x(GJ.jac_action(x0,gc.pack_x(S.coef(z),0.,S.S),S.S),S.S);C_=S.coef(z)[K]
print('raw row K: |Y|',np.linalg.norm(yraw[K]),' hermitian defect',np.linalg.norm(yraw[K]-np.conj(yraw[K][::-1])),' parity defect',np.linalg.norm(yraw[K]+yraw[K][::-1]))
print('z real part of coef (should be 0)',np.linalg.norm(C_.real),np.linalg.norm(C_.imag))
