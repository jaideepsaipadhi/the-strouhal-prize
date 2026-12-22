# C': mu_eps(rho) with eps*lam*nu*|grad u|^2 kept back, plus coupling sums c(rho)=sum_l rho^l (sup|U_l|^2+sup|grad U_l|^2)^(1/2)
import sys,os,json;out='/tmp/tail/const.json';jobs=eval(os.environ['JOBS']);sys.argv=['x','1.0','140']
src=open('/tmp/tail/ct.py').read();src=src[:src.index("if __name__")]
EPS=float(os.environ.get('EPS','.15'))
src=src.replace("kap=(1-al)*lam*nu","kap=(1-EPS-al)*lam*nu").replace(",.02,.97)",",.02,.97-EPS)").replace("np.minimum(.97,","np.minimum(.97-EPS,")
exec(src)
if os.environ.get('SUPS'):
    s=[]
    for l in range(1,K+1):
        f=[np.fft.ifft(np.array([X[K+l][np.where(m[0,:,0]%Nth==t)[0][0]] if len(np.where(m[0,:,0]%Nth==t)[0]) else np.zeros(Nr) for t in range(Nth)]),axis=0)*Nth for X in F5]
        s.append((float(np.sqrt(abs(f[0])**2+abs(f[1])**2).max()),float(np.sqrt(2*abs(f[2])**2+abs(f[3])**2+abs(f[4])**2).max())))
    print('SUPS',json.dumps(s),flush=True)
for lam,rho in jobs:
    v=mu(lam,rho,it=18);print('MU',json.dumps([lam,rho,EPS,v[0]/Om,float(v[1]),float(v[3]/Om)]),flush=True)
