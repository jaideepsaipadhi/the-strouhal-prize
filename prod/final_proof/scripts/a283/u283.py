# 283 §2: Theorem U' constants from the (local-model) majorant with the 283 weight W = (x/R0)^{1/4}. numpy float, IND.
# q_T = Perron root of the tail block (k > Kc); c_in = max_{k in T} sum_{l in K} M_kl / v_k ; c_out^ = max_{k in K} sum_{l in T} M_kl v_l
# (core norm weights 1, tail weights = tail Perron vector; c_in*c_out^ is scale invariant).
# Pass condition (283 Thm U', c_nl = 0):  Ghat_core < Ghat* := (1 - q_T)/(c_in c_out^),  Ghat_core := ||(I - D_K^{-1}E_KK)^{-1}||.
# q_K = Perron root of the core block (if < 1 the majorant alone gives Ghat_core <= 1/(1-q_K)).
# usage: python3 u283.py [Omega D]   (~2 min)
import numpy as np, perron283 as P
print("W=(x/R0)^0.25, local model, K=%d"%P.K)
for nm,cJ,cN in (("model-twist cJ.15 cN.146",0.15,0.146),("model cJ.21 cN.146",0.21,0.146),("cJ.15 cN7.47",0.15,7.47),("modulus cJ1 cN.97",1.0,0.97)):
    for A1 in (0.3,0.86,1.63):
        M=P.mat(A1,cJ,cN,'p',0.25); out=[]
        for Kc in (1,2,3,4,6,10,15):
            c=list(range(0,Kc+1)); t=list(range(Kc+1,M.shape[0]))
            MT=M[np.ix_(t,t)]; qT,vT=P.perron(MT) if len(t)>1 else (MT[0,0],np.ones(1))
            vT=np.abs(np.linalg.eig(MT)[1][:,np.argmax(abs(np.linalg.eig(MT)[0]))].real); vT=vT/vT.max()
            cin=max(M[np.ix_([k],c)].sum()/vT[i] for i,k in enumerate(t))
            cout=max(float(M[k,t]@vT) for k in c)
            qK=P.perron(M[np.ix_(c,c)])[0] if Kc>=1 else 0
            Gs=(1-qT)/(cin*cout) if qT<1 else float('nan')
            out.append(f"Kc={Kc}: qT={qT:.3f} cin={cin:.3g} cout={cout:.3g} G*={Gs:.3g} qK={qK:.3g}")
        print(f"{nm} A1={A1}\n   "+"\n   ".join(out))
