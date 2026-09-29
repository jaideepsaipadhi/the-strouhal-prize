"""ITEM 1, DONE PROPERLY: MEASURE THE MAP THE ANALYSIS ACTUALLY USES.

WHY EVERY EARLIER NUMBER WAS THE WRONG OBJECT. certx/drift/smooth all measured a norm on the PAIR
(psi, om) with ad hoc component weights W/r and W*r -- a ratio of r^2, up to 1024 at R_n = 32. But psi
and om are NOT independent: Delta psi = -om. Weighting them separately measures an operator on an
ARTIFICIALLY ENLARGED SPACE, and nothing about its norm has to converge.

X IS THE WEIGHTED SUP OF THE VELOCITY. The state is u' = grad^perp psi (divergence free); om = curl u' is
determined. So the object to certify is
        source f on the om equation, ||f|| = sup W|f|      -->      u',  ||u'||_X = sup W|u'| .
Both sides unambiguous, no modelling choice, nothing ad hoc.

AND THE CONTINUUM PREDICTION IS ALREADY IN HAND, which makes this a FALSIFIABLE test rather than a
fishing trip. Conjugating by W, the zeroth-order term of W L W^{-1} carries U.grad ln W, and with
ln W = (1/2)ln(1+lam r) + (1/2)ln(1+lam s), s = r(1-cos th):
        U.grad ln W ~ (lam/2)[cos th/(1+lam r) - (s/r)/(1+lam s)]  ->  +1/(2r) ON THE WAKE AXIS.
Integrating along the axis gives exactly the weight's own r^{1/2} growth -- so the weighted resolvent is
bounded iff the perturbation's own decay beats it, and it does: e^{-x/L}, L = 2 lam/Om^2, giving
        sup_x (lam x)^{1/2} e^{-x/L} = e^{-1/2} lam/Om = 16.48 at Re=58, Om=0.46.
*** SO THE PREDICTION IS ||.|| ~ G/|lam_e| ~ 16.5/0.46 ~ 36, h-INDEPENDENT. *** If the measurement lands
near that and holds still under refinement, item 1 closes and sec-53/sec-55 were both chasing an artefact
of the component weights. If it grows, the weight really is incompatible with the resolvent.
"""
import numpy as np, steadyom, landau
print("prediction: ||source->velocity|| ~ e^{-1/2}(lam/Om)/|lam_e| ~ %.1f, h-INDEPENDENT\n"
      % (np.exp(-0.5)*(58/4)/0.46/0.46), flush=True)
print("%-13s %-8s  %-12s  %s"%("grid","dxi","PAIR-norm","sup W|u'| for smooth unit-W om sources"),flush=True)
prev=None
for Nr,Nt in ((42,34),(60,48),(78,62)):
    a,psi,om,D,h = steadyom.solve(Nr,Nt,32.0,58.0,verbose=False,amap=0.80)
    M = landau.Aop(a,psi,om,0.46j).tocsc(); n=M.shape[0]; N=a.n
    W=landau.Wgt(a); R=a.R
    dpair = np.concatenate([(W/R).ravel(),(W*R).ravel(),[1.0]])
    Ab = np.linalg.inv(M.toarray())
    pair = float(np.max(np.sum(np.abs((dpair[:,None]*Ab)/dpair[None,:]),axis=1)))
    out=[]
    for (kxi,kth) in ((0,1),(1,2),(2,3),(3,5)):
        f = np.cos(kxi*np.pi*a.xi[:,None]/np.log(a.Rn))*np.cos(kth*a.T)   # |f| <= 1
        v = np.zeros(n,complex); v[N:2*N] = (f/W).ravel()                 # sup W|f| = 1
        u = Ab@v
        p = u[:N].reshape(a.Nr,a.Nt)
        ur = steadyom.dth(p,a)/R; ut = -steadyom.dxi(p,a.dxi)/R           # u' = grad^perp psi
        out.append(float(np.max(W*np.sqrt(np.abs(ur)**2+np.abs(ut)**2))))
    r="" if prev is None else "   ratios: %.3f | "%(pair/prev[0])+" ".join("%.3f"%(x/y) for x,y in zip(out,prev[1]))
    print("Nr=%3d Nt=%3d  %.5f  %.4e    "%(Nr,Nt,a.dxi,pair)+" ".join("%.4e"%x for x in out),flush=True)
    if r: print(r,flush=True)
    prev=(pair,out)
