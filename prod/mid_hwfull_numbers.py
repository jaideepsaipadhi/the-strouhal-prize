# mid-hw-full: closed-form INDICATIVE re-evaluation of Theorem J with mu = mu0 - kappa_W (seconds). Inputs are guesses.
import math
nu,a,G,Gs,Om=0.04,1.18,3.2,2.83,0.3825
for mu0 in (0.02,0.03):
 for kW in (0.002,0.005,0.01):
  mu=mu0-kW
  for at in (0.2,0.4):
   for Gt in (0.5,1.5):
    e=math.sqrt(kW*Gt); P=(at+e)**2/(4*mu)+a*a/(4*nu); Qp=Gs+e*e/mu
    Y=G+e*(at+e)/mu+2*math.sqrt(Qp*P); lam=math.sqrt(Qp/P)
    print(f"mu0={mu0} kW={kW} mu={mu:.3f} at={at} Gt={Gt} e={e:.3f} YT={Y:.1f} k0>{Y/Om:.0f} sq={math.sqrt(1+lam*lam):.2f}")
