"""Rigorous enclosure of the near-zone residual (the Y of Theorem N), K=0 case, in interval arithmetic.
Inputs are DOUBLES (exactly representable in arb), so the only widening is arithmetic. No FFT anywhere.
Usage: python3 arb_Y.py steadyP_*.npz [prec]
"""
from flint import arb, acb, ctx
import numpy as np, scipy.sparse as sp, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid; from block import poisson_block; from glue import outer_psi_coeffs, WA
from arb_resid import to_acb_mat, matvec, gp2_bands, conv_adv
f = np.load(sys.argv[1]); ctx.prec = int(sys.argv[2]) if len(sys.argv)>2 else 160
Rn=float(f['Rn']); E=int(f['E']); J=int(f['J']); M=int(f['M']); Re=float(f['Re']); nu=2.0/Re
g = Grid(Rn=Rn,E=E,J=J,Nphi=4*M+2,a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
PSI=f['psi']; OM=f['om']
print(f'arb residual: R_n={Rn} E={E} J={J} M={M} Re={Re} prec={ctx.prec}  dim={n}', flush=True)
L, pde, G3 = poisson_block(g, M)
t0=time.time()
Lrows = to_acb_mat(L); G3rows = to_acb_mat(G3)
psi = [acb(float(PSI[i,j].real), float(PSI[i,j].imag)) for i in range(NR) for j in range(nm)]
om  = [acb(float(OM[i,j].real),  float(OM[i,j].imag))  for i in range(NR) for j in range(nm)]
Lpsi = matvec(Lrows, psi, n); Lom = matvec(Lrows, om, n)
e2 = [acb(float(np.exp(2*g.xi[i]))) for i in range(NR)]
def G3e2(v):
    out=[acb(0)]*n
    for i in range(NR):
        blk = matvec(G3rows, [e2[i]*v[i*nm+j] for j in range(nm)], nm)
        for j in range(nm): out[i*nm+j] = blk[j]
    return out
src = G3e2(om)
# advection, k=0: N_0 = adv(psi, om) (single harmonic)
nuA = arb(2)/arb(int(Re)); gp2 = gp2_bands(WA)
Dxi_rows = []
J1=g.J+1
def dxi_field(v):
    out=[acb(0)]*n
    for e in range(g.E):
        D = g.Dxi[e]; base=e*J1
        for i in range(J1):
            for j in range(nm):
                s=acb(0)
                for q in range(J1):
                    d=float(D[i,q])
                    if d!=0.0: s += acb(d)*v[(base+q)*nm+j]
                out[(base+i)*nm+j]=s
    return out
psi_xi = dxi_field(psi); om_xi = dxi_field(om)
mvec=[acb(0,float(m)) for m in range(-M,M+1)]
N0=[acb(0)]*n
for i in range(NR):
    a_xi=[psi_xi[i*nm+j] for j in range(nm)]; a_phi=[mvec[j]*psi[i*nm+j] for j in range(nm)]
    b_xi=[om_xi[i*nm+j] for j in range(nm)];  b_phi=[mvec[j]*om[i*nm+j] for j in range(nm)]
    blk = conv_adv(a_xi,a_phi,b_xi,b_phi,M,gp2)
    for j in range(nm): N0[i*nm+j]=blk[j]
resmax=arb(0)
for i in range(NR):
    if not pde[i]: continue
    for j in range(nm):
        r = nuA*Lom[i*nm+j] - N0[i*nm+j]
        v = r.abs_upper()
        if arb(v) > resmax: resmax = arb(v)
print(f'RIGOROUS enclosure of the om-equation PDE-row residual: |F|_inf <= {resmax.str(10)}   [{time.time()-t0:.0f}s]')
