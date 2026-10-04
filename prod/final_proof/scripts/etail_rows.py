# 54 §6 (C8): new ||A|| blocks and Lip rows of the energy-tail design, formulas + float coefficients.
# Reads etail_sizes.json (headline: ||T||, Lam).  OPEN symbols (C_nabla, c_E, kappa_Q, kappa_tc, kappa_tcQ, theta_T, theta_Y)
# are left symbolic; printed numbers are their coefficients.  FLOAT, INDICATIVE.  < 1 s.
import json, numpy as np
d=json.load(open('etail_sizes.json'))['headline']
nu=2/65; T=d['Tnorm']; Lf=min(d['Lam'])          # binding (smallest) tail Poincare constant = far element
IW=1.584; ag=np.pi**-0.5; KGP=287; tc=np.sqrt(2*KGP); kR=142.48; LipS=506.0; AS=1.56e3   # 47 §3, 43
print(f"inputs: ||T||=1/(nu kappa)={T:.2f}, Lam_min={Lf:.3f}, sqrt(2K_GP)={tc:.2f}, I_W={IW}, Agmon={ag:.4f}, kappa_R={kR}")
print("\n-- ||A|| blocks (X_E = max(X_S, theta_T T), Y_E = Y_S + theta_Y Y_T; l1->l_inf => ||A|| = max of the four) --")
print(f" A_SS = C_S                          : 1.56e3 (43, non-wall; unchanged)")
print(f" A_ST = C_T  (core <- Y_T)           : kappa_Q/theta_Y")
print(f" A_TS = -T L_tc C_S                  : theta_T*||T||*kappa_tc = {T:.2f} theta_T kappa_tc")
print(f" A_TT = T(I - L_tc C_T)              : (theta_T/theta_Y)*||T||*(1+kappa_tcQ) = {T:.2f}(theta_T/theta_Y)(1+kappa_tcQ)")
cc=2*IW; ct=(1/Lf)/np.sqrt(2); ct2=(1/Lf**2)/np.sqrt(2); tt=2*tc*ag/Lf**2
print("\n-- Lip rows into Y_T (DF(x)-DF(y) = 2B(x-y,.), 4 orderings; per unit r, Y_T-scaled by theta_Y) --")
print(f" (c,c)        : 2 I_W C_nabla theta_Y                 = {cc:.3f} theta_Y C_nabla")
print(f" (c,t)+(t,c)  : 2 x (1/Lam + C_nabla/Lam^2)/sqrt2 theta_Y/theta_T = {2*ct:.4f}(1 + {ct2/ct:.4f} C_nabla) theta_Y/theta_T")
print(f" (t,t)        : 2 sqrt(2K_GP) 0.5642 c_E/Lam^2 theta_Y/theta_T^2 = {tt:.4f} c_E theta_Y/theta_T^2")
print(f" T -> interface sup rows (S-side): kappa_R^2 0.5642 c_E/Lam_far / theta_T = {kR**2*ag/Lf:.0f} c_E/theta_T")
print("\n-- scale-free Z2 products (Lip row x ||A|| block) --")
print(f" A_TT x (c,c)      = {cc*T:.1f} theta_T C_nabla (1+kappa_tcQ)     [47: 147 theta_T C_nabla]")
print(f" A_TT x (c,t)+(t,c)= {2*ct*T:.2f}(1+{ct2/ct:.4f} C_nabla)(1+kappa_tcQ)   [47: 8.2(1+C_nabla/4)]")
print(f" A_TT x (t,t)      = {tt*T:.1f} c_E/theta_T (1+kappa_tcQ)          [47: 39 c_E/theta_T, no factor 2]")
print(f" A_TS x Lip_S      = {T*LipS:.3g} theta_T kappa_tc                    [NEW, missing in 47]")
print(f" A_ST x Lip_T      = kappa_Q (2 I_W C_nabla + ...) = {cc:.3f} kappa_Q C_nabla + O(1/theta_T)   [NEW]")
print(f" A_SS x Lip_S      = {AS*LipS:.3g}  (43, unchanged; reference scale)")
ub1=AS*LipS/(cc*T); ub2=AS*LipS/(T*LipS)
print(f"\n theta_T window: kappa_ct < theta_T <~ min({ub1:.3g}/C_nabla, {ub2:.3g}/kappa_tc)  (new A_TS row adds the 2nd cap)")
