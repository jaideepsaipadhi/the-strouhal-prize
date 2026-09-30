from mpmath import mp, mpf, sqrt, pi, log, exp
mp.dps=30
def Gg(nu,D,Tb,Cb,gap,R0=200,variant=0):
    A=D/sqrt(4*pi*nu); e0=A/sqrt(R0)
    M=4000; I=0
    for j in range(1,M+1):
        e=e0*j/M; k=e*Cb/(1-e*Cb); cc=(Tb/2+1)/(1-e*Tb)
        v=2*(cc-(1-k)*gap/e) if variant else 2*(cc-(1-k)/(2*e)); I+=max(v,0)*e0/M
    best=None
    for j in range(1,400):
        es=e0*j/400; k=es*Cb/(1-es*Cb); cc=(Tb/2+1)/(1-es*Tb); de=(1-k)*gap-es*cc
        if de>0:
            val=2*log(e0/es)+1/de
            best=val if best is None or val<best else best
    return exp(I)/(1-e0*Tb)*best, e0
for (nu,D,lab) in [(0.04,1.52,'Re50'),(2/65.,1.3635,'Re65')]:
  for Tb,Cb in [(1.6754,2.6629),(1.5663678,1.6056318),(1.6754,2.68)]:
    print(lab,Tb,Cb,[ (g, float(Gg(nu,D,Tb,Cb,g)[0]), float(Gg(nu,D,Tb,Cb,g,variant=1)[0])) for g in (0.1,0.15,0.2)])
