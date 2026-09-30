# 212 §2: D_h = D_tau + c_h D (A_ROUND4 8b, agrp_r8b l.46) in arb, Re=65 consistent r8c set.
from flint import arb, ctx
ctx.prec=100
nu=arb(2)/65; D=arb('1.3635'); R0=arb(200); A=D/(4*arb.pi()*nu).sqrt(); e0=A/R0.sqrt()
def up(x): return float(arb(x.upper()).mid())
for lab,T,CL,n0,LkJ,a,m2 in [('consistent g=0.93065',  '1.6754','1.42005','3.71793','4.66896','0.56994','12.4415'),
                    ('conservative g=0.9078','1.6754','1.42005','3.8028','4.7048','0.56994','12.5567'),
                    ('mixed (Re50 CL/n0/LkJ, Re65 e0)','1.675108','1.3462','3.5021','4.226','0.533','11.085')]:
    T,CL,n0,LkJ,a,m2=map(arb,(T,CL,n0,LkJ,a,m2)); Zn=arb('0.99998'); qe=1-e0*T; qL=1-e0*CL
    ch=(e0/2)*(CL/qL*LkJ+Zn*n0)+(e0**2/2)*(CL**2/qL**2*LkJ+Zn*T*n0/qe)
    m3=lambda Dt: ((1+a)*LkJ*(Dt+ch)+(Dt+ch)+e0*T*(arb('1.5')*m2+n0/4))/qe
    print('%-34s c_h = %.5f   m3 = %.3f D + %.3f D_tau (= %.3f at D_tau=D)'%(lab,up(ch),up(m3(arb(0))),up(m3(arb(1))-m3(arb(0))),up(m3(arb(1)))))
print('e0',e0)
