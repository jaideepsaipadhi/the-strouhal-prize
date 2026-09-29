# b12_theta_window.py -- doc 75: 54 §6 recomputed for 62's Schur-coercivity gluing.
# FLOAT, INDICATIVE.  < 1 s.  Usage: python3 b12_theta_window.py [> b12_theta_window.log]
#
# Scaled blocks (X_E = max(X_S, theta_T*T), Y_E = Y_S + Y_T, theta_Y = 1 wlog; Lemma M of 63):
#   A = [[C + C Lct S^-1 Ltc C, -C Lct S^-1], [-S^-1 Ltc C, S^-1]],  S = Sigma, ||S^-1|| <= g = 1/gamma_Sigma
#   a_SS = A_SS0 + kct*g*ltc      a_ST = kct*g      a_TS = th*g*ltc      a_TT = th*g
# Z0 (75 §2, exact algebra): I - A L = [[R + C Lct S^-1 Ltc R, 0], [-S^-1 Ltc R, 0]],  R = I - C Lcc
#   row c: eps*(1 + kct*g*beta) + z_cg + z_ce        (NO kappa_ct/theta_T entry any more)
#   row t: th*(g*beta*eps + c_tg)
#   row g: z_gc + z_gg + c_gt/th
#   row e: cG*Xi + z_ec + C_TA/th
# Z2 = max_i sum_j a_ij Lip_j;  target = (1-Z0)^2 / (2 Z2 ||A||)   (64 §4 convention)
import numpy as np, itertools
nu=2/65; kR=142.48; ag=np.pi**-0.5; IW=1.584; L0=299.67; L1=286.96

base=dict(Tnorm=69.82, loss=0.15, A_SS0=3880., sigma_b=1.39, Lam=6.025, K_T=287, c_E=1.0,
          C_grad=10., kct=2.0, ltc=1.0, beta=1.0, eps=0.1, z_cg=0.1, z_ce=0.05, z_gc=0.1, z_gg=0.5,
          c_tg=0.02, c_gt=0.5, cGXi=0.04, z_ec=0.05, C_TA=0.0, bridge='kR2', bridge_on=1)

def model(p, th):
    g=p['Tnorm']/(1-p['loss'])
    LS=L0+L1/p['sigma_b']
    Bk = kR**2 if p['bridge']=='kR2' else kR
    B = p['bridge_on']*2*Bk*ag*p['c_E']/p['Lam']
    LipS = LS + B/th + 2*kR*p['C_TA']/th
    LipT = 2*IW*p['C_grad'] + 2*(1/p['Lam']+p['C_grad']/p['Lam']**2)/np.sqrt(2)/th \
           + 2*np.sqrt(2*p['K_T'])*ag*p['c_E']/(p['Lam']**2*th**2)
    aSS=p['A_SS0']+p['kct']*g*p['ltc']; aST=p['kct']*g; aTS=th*g*p['ltc']; aTT=th*g
    Z2S=aSS*LipS+aST*LipT; Z2T=aTS*LipS+aTT*LipT
    rows=dict(c=p['eps']*(1+p['kct']*g*p['beta'])+p['z_cg']+p['z_ce'],
              t=th*(g*p['beta']*p['eps']+p['c_tg']),
              g=p['z_gc']+p['z_gg']+p['c_gt']/th,
              e=p['cGXi']+p['z_ec']+p['C_TA']/th)
    Z0=max(rows.values()); Z2=max(Z2S,Z2T); An=max(aSS,aST,aTS,aTT)
    tgt=(1-Z0)**2/(2*Z2*An) if Z0<1 else 0.0
    return dict(g=g,B=B,LipS=LipS,LipT=LipT,aSS=aSS,aST=aST,aTS=aTS,aTT=aTT,Z2S=Z2S,Z2T=Z2T,
                rows=rows,Z0=Z0,Z2=Z2,An=An,tgt=tgt)

def scan(p, lo=-3, hi=5, n=4001):
    ths=np.logspace(lo,hi,n); R=[model(p,t) for t in ths]
    ok=[t for t,r in zip(ths,R) if r['Z0']<1]
    best=max(zip(ths,R),key=lambda x:x[1]['tgt'])
    w12=[t for t,r in zip(ths,R) if r['tgt']>=1e-12]
    return ths,R,ok,best,w12

def report(name,p):
    ths,R,ok,best,w12=scan(p)
    th,r=best
    win=f"[{ok[0]:.3g}, {ok[-1]:.3g}]" if ok else "EMPTY"
    w=f"[{w12[0]:.3g}, {w12[-1]:.3g}]" if w12 else "none"
    bind=max(r['rows'],key=r['rows'].get)
    zb='T' if r['Z2T']>r['Z2S'] else 'S'
    print(f"{name:34s} Z0<1:{win:22s} th*={th:8.3g} Z0={r['Z0']:.3f}({bind}) Z2={r['Z2']:.3g}({zb}) "
          f"||A||={r['An']:.3g} target={r['tgt']:.3g}  tgt>=1e-12 on {w}")
    return th,r

if __name__=='__main__':
    p=dict(base); g=p['Tnorm']/(1-p['loss'])
    print("== 75 / b12: theta_T window under 62's Schur gluing (FLOAT, INDICATIVE) ==")
    print(f"g=1/gamma_Sigma={g:.2f} (||T||={p['Tnorm']}, (b)-loss {p['loss']}); L_S={L0+L1/p['sigma_b']:.1f}")
    print("\n-- coefficient table (theta_Y=1) --")
    print(f" a_ST = kct*g = {g:.1f} kct ; a_TS = {g:.1f} th ltc ; a_TT = {g:.1f} th ; a_SS += {g:.1f} kct ltc")
    for lam in (6.025,4.0):
        print(f" Lam={lam}: bridge kR^2: {2*kR**2*ag/lam:.0f} c_E/th ; bridge kR (58 reading): {2*kR*ag/lam:.1f} c_E/th ;"
              f" (c,t)+(t,c): {np.sqrt(2)/lam:.4f}(1+{1/lam:.3f}C)/th ; (t,t) K=287: {2*np.sqrt(574)*ag/lam**2:.4f} c_E/th^2")
    print("\n-- Z2 products (scale-free parts) --")
    print(f" row T: th*g*(ltc*L_S + 3.168 C)  = th*({g*506.3:.3g} ltc + {g*3.168:.1f} C)")
    print(f" row T bridge: g*ltc*B = {g*2*kR**2*ag/6.025:.3g} ltc c_E  (theta_T-FREE)")
    print(f" row S bridge: a_SS*B/th = {p['A_SS0']*2*kR**2*ag/6.025:.3g} c_E/th ; row S core: a_SS*L_S = {p['A_SS0']*506.3:.3g}")
    print(f" row S a_ST*LipT: kct*g*3.168C = {g*3.168:.1f} kct C")
    print("\n-- scenarios (scan th in [1e-3,1e5]) --")
    report("plug-in (64 GP-E consistent)",p)
    for k,v in [('eps',1e-6),('eps',0.0),('bridge_on',0),('bridge','kR'),('Tnorm',46.4),('K_T',130),
                ('kct',0.6),('kct',10.),('ltc',0.1),('ltc',10.),('C_grad',100.),('c_gt',0.05),('z_gg',0.1),
                ('Lam',4.0),('C_TA',10.)]:
        q=dict(p); q[k]=v; report(f"{k}={v}",q)
    q=dict(p); q.update(eps=1e-6,z_gg=0.1); report("eps=1e-6, z_gg=0.1",q)
    q=dict(p); q.update(eps=1e-6,z_gg=0.1,bridge_on=0); report("eps=1e-6, z_gg=0.1, bridge off",q)
    q=dict(p); q.update(eps=1e-6,z_gg=0.1,bridge='kR'); report("eps=1e-6, z_gg=0.1, bridge kR",q)
    print("\n-- optimal-th detail, plug-in --")
    th,r=report("plug-in",p)
    for k in ('g','B','LipS','LipT','aSS','aST','aTS','aTT','Z2S','Z2T','rows'): print(f"  {k} = {r[k]}")
    print("\n-- analytic edges (plug-in) --")
    print(f" lower (Z0 row g): th > c_gt/(1-z_gc-z_gg) = {p['c_gt']/(1-p['z_gc']-p['z_gg']):.3g}")
    print(f" upper (Z0 row t): th < 1/(g*beta*eps+c_tg) = {1/(g*p['beta']*p['eps']+p['c_tg']):.3g}")
    print(f" non-empty iff c_gt*(g*beta*eps+c_tg) < 1-z_gc-z_gg")
    print(f" Z2 balance S=T (large-th regime): th_bal ~ a_SS*L_S/(g*(ltc*L_S+3.168C)) = "
          f"{p['A_SS0']*506.3/(g*(506.3+31.7)):.3g}")
    print(f" bridge <= core Lip (S row): th >= B/L_S = {2*kR**2*ag/6.025/506.3:.3g}")
