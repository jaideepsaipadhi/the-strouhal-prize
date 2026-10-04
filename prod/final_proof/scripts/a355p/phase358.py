#!/usr/bin/env python3
"""358: phase factors Xi, P of the loop perturbation (354 Lemma P) from the clean ring harmonics of the orbit.  Float => IND.
Per radius r (TRACE_R, element auto-selected, trace232 prefix re-used exactly as trace242 does):
  f_k(eta) = sum_m omega_km(r) e^{i m th},  eta = r sin th/sqrt(nu r)  (arc x>0, |eta|<=ETA),  weight e^{BETA eta^2}
  A_k(r)  = r sqrt(nu) ||f_k||_w                         (242 similarity trace)
  phi_k(r)= arg <f_k(r), f_k(r_ref)>_w                    (profile-overlap phase, continuous in r)
Fits over the radii (least squares):  theta_k = dphi_k/dr (phase rate),  gamma_k = -d ln A_k/dr.
Time-shift symmetry (H4) kills phases of the form k*c(r) -> the surviving phase gradient is delta_k = theta_k - k*theta_1.
  P_k = 1 + |delta_k| / |theta_k + i gamma_k|   (beta'-row relative to the alpha-row: R_beta ~ beta' xbar vs alpha d_x xbar)
  P   = sum_k A_k P_k / sum_k A_k ;  Xi0 = 2 sum_k A_k ;  Xi = P*Xi0   (at the mid radius)
  also P_mod = 1 + sum_k A_k|theta_k|/|theta_k+i gamma_k| ... / sum A_k  (no Lemma P: full phase gradient kept; cf 354 'P=10' row)
h^perp row NOT included (needs joint346 Sigma^-1 C columns, 354 §4 item 5).
usage (from scripts/): GAL_R=<R> OMP_NUM_THREADS=1 python3 a355p/phase358.py ORBIT.npz [r1,r2,...] [ETA=11]  -> a355p/phase358_<orbit>.json"""
import sys, os, json, math, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
ORB = os.path.abspath(sys.argv[1])
RADII = [float(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else [265, 270, 275, 280, 285]
ETA = float(sys.argv[3]) if len(sys.argv) > 3 else 11.0; BETA = float(os.environ.get('BETA', '0.25'))
import numpy as np
if os.environ.get('PHASE358_CHILD'):          # child: one radius, prints JSON of the ring coefficients
    src = open(os.path.join(SC, 'a232', 'trace232.py')).read().split("col = [at(xv)")[0]
    sys.argv = ['trace232.py', ORB, '1.0']; g = {'__file__': os.path.join(SC, 'a232', 'trace232.py'), '__name__': 't232'}
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, 'trace232_prefix', 'exec'), g)
    om = g['om']; print(json.dumps(dict(r=float(g['R']), K=int(g['K']), Om=float(g['Om']), nu=float(g['nu']), m=g['mm'][0].tolist(),
                                       re=om.real.tolist(), im=om.imag.tolist()))); sys.exit(0)
def elem_for(r):     # element index containing r (gal basis via gs_sup)
    code = ("import sys,os;sys.argv=['gs_sup',%r];sys.path[:0]=[%r,%r,%r];import gs_sup as G;"
            "print(next(i for i,(a,b) in enumerate(G.Bs.elems) if float(a)<=%r<=float(b)))") % (ORB, SC+'/a232', SC, SC+'/gal', r)
    return int(subprocess.check_output([sys.executable, '-c', code], env=os.environ, stderr=subprocess.DEVNULL).decode().split()[-1])
rings = []
for r in RADII:
    env = dict(os.environ, PHASE358_CHILD='1', TRACE_R=str(r), TRACE232_ELEM=str(elem_for(r)))
    out = subprocess.check_output([sys.executable, __file__, ORB], env=env).decode().strip().splitlines()[-1]
    rings.append(json.loads(out)); print(f"[phase358] ring r={rings[-1]['r']:.3f} read", flush=True)
K, nu, Om = rings[0]['K'], rings[0]['nu'], rings[0]['Om']
def prof(d, k):
    r = d['r']; w = math.sqrt(nu*r); tm = math.asin(min(1.0, ETA*w/r)); th = np.linspace(-tm, tm, 4001); eta = r*np.sin(th)/w
    c = np.array(d['re'])[k+K] + 1j*np.array(d['im'])[k+K]
    return eta, np.exp(1j*np.outer(th, np.array(d['m']))) @ c, np.exp(BETA*eta**2)
iref = len(rings)//2; rs = np.array([d['r'] for d in rings]); per = []
for k in range(1, K+1):
    er, fr, wr = prof(rings[iref], k); A, ph = [], []
    for d in rings:
        eta, f, w = prof(d, k); fr_i = np.interp(eta, er, fr.real) + 1j*np.interp(eta, er, fr.imag)
        A.append(d['r']*math.sqrt(nu)*math.sqrt(np.trapezoid(np.abs(f)**2*w, eta)))
        ph.append(np.angle(np.trapezoid(f*np.conj(fr_i)*w, eta)))
    ph = np.unwrap(np.array(ph)); A = np.array(A)
    th_k = np.polyfit(rs, ph, 1)[0]; ga_k = -np.polyfit(rs, np.log(A), 1)[0]
    per.append(dict(k=k, A=A.tolist(), phase=ph.tolist(), theta=th_k, gamma=ga_k))
th1 = per[0]['theta']
for p in per:
    p['delta'] = p['theta'] - p['k']*th1; den = abs(complex(p['theta'], p['gamma']))
    p['P_k'] = 1 + abs(p['delta'])/den; p['Pmod_k'] = 1 + abs(p['theta'])/den
Am = np.array([p['A'][iref] for p in per]); P = float((Am*[p['P_k'] for p in per]).sum()/Am.sum())
Pmod = float((Am*[p['Pmod_k'] for p in per]).sum()/Am.sum()); Xi0 = 2*float(Am.sum())
# stability: P from each adjacent radius pair
Ppair = []
for i in range(len(rs)-1):
    th = [(p['phase'][i+1]-p['phase'][i])/(rs[i+1]-rs[i]) for p in per]; ga = [-(math.log(p['A'][i+1]/p['A'][i]))/(rs[i+1]-rs[i]) for p in per]
    Pk = [1 + abs(th[j]-(j+1)*th[0])/abs(complex(th[j], ga[j])) for j in range(K)]; Ppair.append(float((Am*Pk).sum()/Am.sum()))
print(f"orbit {os.path.basename(ORB)} Omega={Om:.6f} K={K} radii={rs.round(2).tolist()} ETA={ETA} BETA={BETA}")
for p in per: print(f" k={p['k']} A(mid)={p['A'][iref]:.3e} theta={p['theta']:+.4f} (k*theta1={p['k']*th1:+.4f}) gamma={p['gamma']:+.3e} delta={p['delta']:+.3e} P_k={p['P_k']:.3f}")
print(f"P = {P:.4f}  (pairwise {[round(v,3) for v in Ppair]})  P_mod(no Lemma P) = {Pmod:.3f}  Xi0 = {Xi0:.4e}  Xi = P*Xi0 = {P*Xi0:.4e}")
print(f"354 gate: P*G <= 7.4 with G=1.00567 -> {'PASS' if P*1.00567 <= 7.4 else 'FAIL'} ; Z1 row: P<=1 0.085, P<=3 0.099 ; h^perp row not included ; IND")
json.dump(dict(orbit=os.path.basename(ORB), radii=rs.tolist(), ETA=ETA, BETA=BETA, Omega=Om, per_k=per, P=P, P_pairs=Ppair, P_mod=Pmod, Xi0=Xi0, Xi=P*Xi0),
          open(os.path.join(HERE, f"phase358_{os.path.splitext(os.path.basename(ORB))[0]}.json"), 'w'), indent=1)
