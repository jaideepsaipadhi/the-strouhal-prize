# a349: indicative interface-block arithmetic (numpy float => IND)
import numpy as np, json
f=json.load(open('../a343/fac343_K3_n160_r280.json')); j=json.load(open('../a346/joint346_K1_n480_cn0.544.json'))
EΣ=0.098; zKr=f['z_Kr']; zrK=f['z_rK']; qr=f['q_r']; G=2.86; Bw=9.10; prop=0.1062/0.113
# (1) split S-row Perron (346 §3) and with amplitude propagated to R0
for lab,s in [('r280',1.0),('R0 prop',prop)]:
    M=np.array([[EΣ,zKr*s],[zrK*s,qr]]); print(lab,'rho split',max(abs(np.linalg.eigvals(M))))
# (2) core->far / far->core at x=R0, k!=0 (pipeline units)
rawX=0.05606  # ||X_Kr|| k=1, BS endpoint kernel, same exp kernel at R0 by Lemma 322.1
z_fc=G*rawX*prop; z_cf=zrK*prop
print('k!=0: z_fc=%.3f z_cf=%.3f product=%.3f'%(z_fc,z_cf,z_fc*z_cf))
# (3) k=0 back-reaction: L2 class vs flux class
cS2=12; NA=1154; nuinv=32.5
print('k=0 far->core amplification L2 %.3g, flux %.3g'%(cS2*NA,cS2*nuinv))
# (4) A-row cost if left split: 346 assemble rows
print('Z1 split p1/p2 0.140/0.203 vs joint 0.108/0.147; slack 0.1327-0.108=%.4f; split cost %.3f'%(0.1327-0.108,0.140-0.108))
# (5) perturbative A-row increment of the R0 coupling: t*ell_0S*z_cf*z_fc/(1-z_cf*z_fc)
t=0.105; l0S=j['ell_0S']; p=z_fc*z_cf
print('pert A-row increment k!=0 = %.4f'%(t*l0S*p/(1-p)*Bw/Bw))
print('k=0 pert. increment (flux class) ~ z_A-scale x', cS2*nuinv*G)
