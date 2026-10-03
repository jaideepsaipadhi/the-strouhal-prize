# 289 §3.3: smallest K_c with q_T + n_T < 1 at A1 = 0.80 (trace amplitudes, c_N 7.47, N1 fix, W 1/4). IND.
import perron289 as Q
for nm,c1,c2 in (("cJ .15/.15",0.15,0.15),("cJ .33/.15",0.33,0.15),("cJ .43/.15",0.43,0.15)):
    M=Q.mat(0.80,c1,c2,7.47,'trace')
    for Kc in (5,6,8,10,15):
        qT,cin,cout,qK,nT,nK,Gs=Q.uprime(M,Kc,True)
        print(f"{nm} Kc={Kc}: qT={qT:.3f} nT={nT:.3f} cin={cin:.3g} cout={cout:.3g} G*={Gs:.3g}")
