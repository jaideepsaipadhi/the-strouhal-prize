# 293: loop288 + level-2 readout repair (C0 on n0, F1 on k' part of n1, 1/g* in c_tau); RATEG=g* replaces decay rate (variant B).
# Run: PHIK=1.266553 D2FAC=1.327080 C0=.. F1=.. IGS=.. [RATEG=..] R0V=300 bash loop293.sh
K=${PHIK:-1.266553}
CD=$(python3 -c "print(1.451011*$K)"); RW=$(python3 -c "print('%.6f %.6f 0.74 1.334'%(0.382*$K,0.425*$K))")
cd /root/cyl/prod/re65 && OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=${PPL_D:-1.47} QT=${QT:-0} VARIANTS=0 CD=$CD ROWS="$RW" python3 -c "
import sys, os; sys.argv=['agrp_unified.py']; s=open('agrp_unified.py').read(); E=os.environ
def rep(a,b):
    global s; assert s.count(a)==1, a; s=s.replace(a,b)
rep('d2f = up(d2)*PAD', 'd2f = up(d2)*PAD*float(E[\"D2FAC\"])')
rep('Gw = np.sqrt(Gw2); n0 = Gw/(math.sqrt(gf)*qe); n1 = np.hypot(Gw/qC, n0)', 'Gw = np.sqrt(Gw2); n0 = C0*Gw/(math.sqrt(gf)*qe); n1 = np.hypot(FK1*Gw/qC, n0)')
rep('m2 = ((1+a_up)+ep_up*Tf*IGS/2/qe)/qe*LkJ+1/qe'.replace('IGS/2','/(2*gf'+')'*0) if False else 'm2 = ((1+a_up)+ep_up*Tf/(2*gf*qe))/qe*LkJ+1/qe', 'm2 = ((1+a_up)+ep_up*Tf*IGS/(2*qe))/qe*LkJ+1/qe')
rep('n0t = G/(math.sqrt(gf)*q); n1t = math.hypot(G/(1-ep_up[-1]*Cf), n0t)', 'n0t = C0*G/(math.sqrt(gf)*q); n1t = math.hypot(FK1*G/(1-ep_up[-1]*Cf), n0t)')
rep('m = ((1+a_up[-1])+ep_up[-1]*Tf/(2*gf*q))/q*L+1/q', 'm = ((1+a_up[-1])+ep_up[-1]*Tf*IGS/(2*q))/q*L+1/q')
rep('gf = float(g.lower())/PAD;', 'gf = float(g.lower())/PAD; C0=float(E[\"C0\"]); FK1=float(E[\"F1\"]); IGS=float(E[\"IGS\"]);')
if E.get('RATEG'):
    rep('Q = Q*math.exp(-gf*rl[i]*h)', 'Q = Q*math.exp(-RG*rl[i]*h)'); rep('1/(gf*rl[-1]**2)', '1/(RG*rl[-1]**2)')
    rep('math.exp(-gf*(cum[i]', 'math.exp(-RG*(cum[i]'); rep('(1-math.exp(-gf*rT))', '(1-math.exp(-RG*rT))')
    rep('IGS=float(E[\"IGS\"]);', 'IGS=float(E[\"IGS\"]); RG=float(E[\"RATEG\"]);'); rep('r0 = gf*rl[0]', 'r0 = RG*rl[0]')
exec(compile(s,'agrp_unified.py','exec'))"
