import sys
s=open('a5_border.py').read(); cut=s.index('res = {}')
code=s[:cut]+'''
o=slice(D['off'][0],D['off'][0]+D['sz'][0]); L0=A[o,o]; UD=U[o,0]; VD=V[0,o]; UR=U[o,2]
sv=sla.svdvals(L0); z=np.linalg.solve(L0,UD)
M=np.block([[L0,UD[:,None]],[VD[None,:],np.array([[C[0,0]]])]]); svb=sla.svdvals(M)
print("RES N%d: sigma_min(L0)=%.2e (next %.2e)  s_D = 1 - V_D L0^-1 U_D = %.3e  (V_D L0^-1 U_D = %.4f)  sigma_min(L0|D bordered)=%.2e  |L0^-1 U_D|=%.2e"%(N,sv[-1],sv[-2],C[0,0]-VD@z,VD@z,svb[-1],np.abs(z).max()))
'''
exec(compile(code,'x','exec'))
