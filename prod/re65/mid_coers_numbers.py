# mid-coer-schur: closed-form INDICATIVE evaluation of Theorem J threshold (seconds). Inputs are guesses; see MID_COER_SCHUR.md
import math
nu,a,G,Gs,Om,mu=0.04,1.18,3.2,2.83,0.3825,0.02
kW=nu-mu
print("baseline Y0",a*math.sqrt(Gs/nu)+G)
for at in (0.2,0.4):
  for Gt in (0.5,1.5):
    e=math.sqrt(kW*Gt); P=(at+e)**2/(4*mu)+a*a/(4*nu); Qp=Gs+e*e/mu
    Y=G+e*(at+e)/mu+2*math.sqrt(Qp*P); lam=math.sqrt(Qp/P)
    print(f"at={at} Gt={Gt} e={e:.3f} YT={Y:.2f} k0>{Y/Om:.1f} lam*={lam:.2f} sqrt(1+lam^2)={math.sqrt(1+lam*lam):.2f}")
# naive Schur across k0 (Prop S): theta_Q=8*at*at_rho*C_s must be < mu
for k0 in (36,50,100,1000):
  m=k0*Om-(a*math.sqrt(Gs/nu)+G); b=math.sqrt(Gs/nu)+a/nu; Cs=(b+math.sqrt(b*b+4*m/nu))/(2*m)
  print(k0,"C_s",round(Cs,3),"theta_Q/(at*at_rho)",round(8*Cs,2),"vs mu",mu)
