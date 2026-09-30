from mpmath import mp, sqrt, pi, log, exp
nu=2/65.; D=1.3635; R0=200; A=D/sqrt(4*pi*nu); e0=A/sqrt(R0)
for Tb,Cb in [(1.6754,2.6629),(1.5663678,1.6056318)]:
  M=4000; I=0
  for j in range(1,M+1):
    e=e0*j/M; k=e*Cb/(1-e*Cb); cc=(Tb/2+1)/(1-e*Tb); v=2*(cc-(1-k)/(2*e)); I+=max(v,0)*e0/M
  Gi=exp(I)/(1-e0*Tb)
  print('A',A,'e0',e0,'Tb',Tb,'I',I,'Gamma_int',Gi)
