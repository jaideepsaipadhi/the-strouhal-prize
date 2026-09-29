"""Certified ||F(xbar)||_rho : the weighted l^1 coefficient norm of the near-zone residual (Theorem N's Y, up to
the factor ||A||_{rho->*}).  K = 0 case; the K-harmonic case adds the rho_t^{|k|} weights and the same code path.
Usage: python3 arb_Ynorm.py steadyP_*.npz [prec]
"""
from flint import arb, acb, ctx
import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid; from block import poisson_block, WA
from arb_resid import to_acb_mat, matvec, gp2_bands, conv_adv
from arb_norm import cheb_coef_matrix, weighted_l1
f = np.load(sys.argv[1]); ctx.prec = int(sys.argv[2]) if len(sys.argv)>2 else 160
Rn=float(f['Rn']); E=int(f['E']); J=int(f['J']); M=int(f['M']); Re=float(f['Re'])
g = Grid(Rn=Rn,E=E,J=J,Nphi=4*M+2,a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
L, pde, G3 = poisson_block(g, M)
Lrows = to_acb_mat(L); G3rows = to_acb_mat(G3)
psi=[acb(float(f['psi'][i,j].real),float(f['psi'][i,j].imag)) for i in range(NR) for j in range(nm)]
om =[acb(float(f['om'][i,j].real), float(f['om'][i,j].imag))  for i in range(NR) for j in range(nm)]
Lpsi=matvec(Lrows,psi,n); Lom=matvec(Lrows,om,n)
e2=[acb(float(np.exp(2*g.xi[i]))) for i in range(NR)]
src=[acb(0)]*n
for i in range(NR):
    blk=matvec(G3rows,[e2[i]*om[i*nm+j] for j in range(nm)],nm)
    for j in range(nm): src[i*nm+j]=blk[j]
J1=g.J+1
def dxi_field(v):
    out=[acb(0)]*n
    for e in range(g.E):
        D=g.Dxi[e]; base=e*J1
        for i in range(J1):
            for j in range(nm):
                s=acb(0)
                for q in range(J1):
                    d=float(D[i,q])
                    if d!=0.0: s+=acb(d)*v[(base+q)*nm+j]
                out[(base+i)*nm+j]=s
    return out
psi_xi=dxi_field(psi); om_xi=dxi_field(om)
gp2=gp2_bands(WA); mv=[acb(0,float(m)) for m in range(-M,M+1)]
N0=[acb(0)]*n
for i in range(NR):
    blk=conv_adv([psi_xi[i*nm+j] for j in range(nm)],[mv[j]*psi[i*nm+j] for j in range(nm)],
                 [om_xi[i*nm+j] for j in range(nm)], [mv[j]*om[i*nm+j] for j in range(nm)], M, gp2)
    for j in range(nm): N0[i*nm+j]=blk[j]
nuA=arb(2)/arb(Re)
Fom=[[ (nuA*Lom[i*nm+j]-N0[i*nm+j]) if pde[i] else acb(0) for j in range(nm)] for i in range(NR)]
Fps=[[ (Lpsi[i*nm+j]+src[i*nm+j])   if pde[i] else acb(0) for j in range(nm)] for i in range(NR)]
Tm=cheb_coef_matrix(g.J)
print(f'||F||_rho for R_n={Rn} E={E} J={J} M={M} Re={Re}, prec={ctx.prec}')
print(f'{"rho_r":>7} {"rho_th":>7} {"||F_om||_rho":>18} {"||F_psi||_rho":>18}')
for rr,rt in ((1.0,1.0),(1.05,1.02),(1.1,1.05)):
    a=weighted_l1(Fom,g,M,rho_r=rr,rho_th=rt,Tm=Tm)
    b=weighted_l1(Fps,g,M,rho_r=rr,rho_th=rt,Tm=Tm)
    print(f'{rr:7.2f} {rt:7.2f} {a.str(8):>18} {b.str(8):>18}', flush=True)
