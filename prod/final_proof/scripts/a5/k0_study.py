import sys
s=open('a5_border.py').read(); cut=s.index('res = {}')
code=s[:cut]+'''
o=slice(D['off'][0],D['off'][0]+D['sz'][0]); L0=A[o,o]; UD=U[o,0]; VD=V[0,o]
M=np.block([[L0,UD[:,None]],[VD[None,:],np.array([[C[0,0]]])]])
for nm,X in (("L0",L0),("L0 bordered (D col, drag row)",M),("L0 equil",equil(L0)[0])):
    Uu,s_,Vt=sla.svd(X); print("%-32s sigma_min %s  max %.2e"%(nm," ".join("%.2e"%v for v in s_[-3:][::-1]),s_[0]))
Uu,s_,Vt=sla.svd(L0); v=Vt[-1]; lft=Uu[:,-1]
print("L0 left-null . U_D/|U_D| = %.3e ; right-null . V_D/|V_D| = %.3e"%(abs(lft@UD)/np.linalg.norm(UD),abs(v@VD)/np.linalg.norm(VD)))
# where does the null vector live: field (psi/omega), radial node
Q=D['pc']._Q(0); z=Q@v; mm=S.Nx*S.Np; ps=np.abs(z[:mm]).reshape(S.Nx,S.Np); om=np.abs(z[mm:]).reshape(S.Nx,S.Np)
print("null vec energy psi %.3f omega %.3f ; radial profile (max over phi) psi:"%( (ps**2).sum()/(np.abs(z)**2).sum(), (om**2).sum()/(np.abs(z)**2).sum()), " ".join("%.2f"%x for x in ps.max(1)/ps.max()))
print(" omega radial:", " ".join("%.2f"%x for x in om.max(1)/om.max()))
print(" angular psi at argmax row:", " ".join("%.2f"%x for x in ps[ps.max(1).argmax()]/ps.max()))
'''
exec(compile(code,'x','exec'))
