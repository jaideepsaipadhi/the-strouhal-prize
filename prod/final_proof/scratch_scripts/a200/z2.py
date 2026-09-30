from mpmath import mp, mpf, sqrt, quad, iv
import gg
mp.dps=20
R0=200
for nu,D,lab in [(0.04,1.52,'Re50'),(2/65.,1.3635,'Re65')]:
  cphi=sqrt(R0*nu)
  for emax in (57,70):
    for gap in (0.1,0.15,0.2,0.3):
      g2=3+4*gap
      n2=quad(lambda e:(2*cphi/(1+nu*e**2/2))**2*e**g2,[6,emax])
      G=gg.Gg(nu,D,1.6754,2.6629,gap)[0]
      Z=2*G*sqrt(n2)/sqrt(R0)
      print(lab,emax,gap,'norm %.0f'%sqrt(n2),'Gg %.2f'%G,'Z2par %.0f'%Z, ' Y(b0=69,Z1=0) %.2e  Y(b=260) %.2e'%(1/(4*(Z+23)*69),1/(4*(Z+23)*260)))
