"""Runs programs of the proof for Re = 50 again and compares what they print with the logs in the repository.
   First:  bash build.sh ; python3 setup_data.py
   usage:  python3 check_all.py            the short programs (about ten minutes together)
           python3 check_all.py --long     also the checks that take some minutes each and the last steps of the eliminations
           python3 check_all.py NAME ...   only these ;    --list: names and commands
   The large computations themselves are described in ../REPRODUCE.md .
   Result for every program:  "identical" , "same text, numbers differ by at most ..." (up to two per cent) , or the line that differs most.   Running times in the logs are ignored.
   On another processor quantities of the size of the rounding errors can change; such lines have to be looked at."""
import sys,os,re,subprocess,time
S=os.path.dirname(os.path.abspath(__file__));W='/tmp/w9';D='../../data/re50/final/explicit_wake.npz';X='/tmp/w915/';Y='/tmp/w917/'
SOL=','.join(X+n+'.npz' for n in ('tA','tF','tD','tE','tZ'));TAB=[Y+n+'.npz' for n in ('f3_1a','f3_1b','f3_2a','f3_2b','f3_3a','f2_4a','f2_5a','f2_5b')]
# name , long? , folder , commands (their outputs one after the other) , stored log , what
T=[
('last_arb',0,'a922',['python3 last_arb.py'],'a922/run/last_arb.log','the last inequality (Proposition 8.1, Section 9) in ball arithmetic'),
('last',0,'a922',['python3 last.py'],'a922/run/last.log','the same in floating point, with a table'),
('sec6',0,'a922',['python3 sec6_arb.py'],'a922/run/sec6_arb.log','numbers of Section 6 and Lemma 7.2'),
('elementary',0,'a922',['python3 elementary.py'],'a922/run/elementary.log','elementary numbers of Sections 7 and 8'),
('sum914',0,'a908',['python3 sum914.py run914/logs/B5 run914/logs/far27.log run914/logs/ends27.log'],'a908/run914/total914.txt','residual of the flow: table of 914'),
('join0',0,'a923',['python3 join0.py /tmp/w914/i_wake0.npz %s 199296.80'%D],'a923/run/join0.log','the flow at the circle r = 199,296.8'),
('joink',0,'a923',['. ./env914.sh; python3 joink.py'],'a923/run/joink.log','the flow at the circles of the harmonics 1 to 3'),
('circles',0,'a923',['. ./env914.sh; python3 circles.py'],'a923/run/circles.log','the same in extended precision'),
('farres',1,'a923',['python3 farres.py %s 199296'%D,'python3 farres.py %s 2.03e11 T'%D,'python3 farres.py %s 3.366e10 T'%D],'a923/run/farres.log','the explicit wake for all r > 199,296'),
('total',0,'a923',['python3 total923.py ../a908/run914/bounds914.txt run/join0.log run/joink.log'],'a923/run/total.log','residual of the flow: total (Proposition 4.1)'),
('first',0,'a923',['. ./env.sh; python3 first.py'],'a923/run/first.log','the flow depends on time'),
('r2',0,'a923',['python3 r2.py %s'%D],'a923/run/r2.log','the bounds (6.1)'),
('rinf',0,'a923',['python3 rinf.py %s 957257114.034913'%D],'a923/run/rinf.log','the region r > R_inf'),
('explicit_far',0,'a923',['python3 explicit_far.py %s 6.2811'%D],'a923/run/explicit_far.log','the explicit part of the steady solutions'),
('nodes',0,'a923',['python3 nodes.py'],'a923/run/nodes.log','the numbers K(d,n)'),
('sumR',0,'a908',['CERT=%s python3 sumR.py run915/final/L0.npz run915/final/L2.npz,run915/final/L2b.npz 8.9e-4 run919/K12.npz'%SOL],'a908/run919/sumR.txt','sum of the residuals of the 35 solutions'),
('joinT',0,'a923',['python3 join0.py %stZ.npz %s 33660220619.366 %sn/tan28_absorbed_104.npz'%(X,D,Y)],'a923/run/joinT.log','the solutions at the circle r = R_e'),
('joinx',0,'a923',['python3 joinx.py %ssmall/ws28.npz %stails28.npz ../a909/beta916.npz %stA.npz %stF.npz %stD.npz %stE.npz'%(Y,Y,X,X,X,X)],'a923/run/joinx.log','the solutions at the other circles'),
('axisL',0,'a923',['python3 axisL.py %smA.npz %smF.npz'%(X,X)],'a923/run/axisL.log','the jumps of the functionals'),
('wakeprod',0,'a923',['. ./env.sh; python3 wakeprod.py %s'%' '.join(TAB[5:])],'a923/run/wakeprod.log','products of tails and flow'),
('xfar',0,'a908',['CERT=%s ROT=%sn/rotG.npz python3 xfar17.py %sws28.npz'%(SOL,Y,X)],None,'the explicit part far out (the three numbers of the next line)'),
('xsum',0,'a908',['MXF=%sMXd2.npz TABS=%s python3 xsum17.py sum %sn/Gb 2.7909 1.3519 0.3205'%(Y,','.join(TAB),Y)],'a909/run917/n/xsum_final.log','Proposition 4.4 from the norms on the radial ranges'),
('modes',0,'a908',['python3 modes17.py %sn/M'%Y],None,'constants of the functionals: E <= 12.05 , C_e <= 22.06'),
('gradX',1,'a923',['python3 gradX.py %stZ.npz %stA.npz %s'%(X,X,D)],'a923/run/gradX.log','gradient of the steady solutions'),
('axis',1,'a923',['. ./env.sh; python3 axis.py /tmp/w914/rkM3.npy %s /tmp/w923/axis.npz'%D],'a923/run/axis.log','the flow on the axis'),
('usharp',1,'a923',['python3 usharp.py /tmp/w923/axis.npz %s'%' '.join(TAB[:7])],'a923/run/usharp.log','the price of U# (after axis)'),
]
a=sys.argv[1:];LONG='--long' in a;pick=[v for v in a if v[0]!='-'];OUT='/tmp/check_re50';os.makedirs(OUT,exist_ok=True);num=re.compile(r'(?<![A-Za-z_])[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?|(?<![\w.])[-+]?\.\d+');clean=lambda l:re.sub(r'\d+(?:\.\d+)? ?s\b','T s',l.rstrip())
def compare(u,v):
    u=[clean(l) for l in u.split('\n') if l.strip()];v=[clean(l) for l in v.split('\n') if l.strip()]
    if u==v: return 1,'identical'
    if len(u)!=len(v): return 0,'DIFFERENT: %d lines instead of %d'%(len(u),len(v))
    w=0;far=''
    for p,q in zip(u,v):
        if num.sub('#',p)!=num.sub('#',q): return 0,'DIFFERENT:\n      now    %s\n      stored %s'%(p[:300],q[:300])
        for x,y in zip(num.findall(p),num.findall(q)):
            x,y=float(x),float(y);e=abs(x-y)/max(abs(x),abs(y)) if x!=y else 0
            if e>w: w=e;far='\n      now    %s\n      stored %s'%(p[:300],q[:300])
    return (2,'same text, numbers differ by at most %.1g of their size'%w) if w<.02 else (0,'NUMBERS DIFFER, by up to %.1g of their size:'%w+far)
if '--list' in a:
    for n,l,d,c,s,t in T: print('%-13s %s\n              in %s:  %s\n              stored: %s'%(n,t,d,' ; '.join(c),s))
    sys.exit()
bad=0
for n,l,d,c,s,t in T:
    if (pick and n not in pick) or (l and not LONG and not pick): continue
    t0=time.time();o='';ok=True
    for q in c:
        r=subprocess.run(['bash','-c',q],cwd=S+'/'+d,capture_output=True,text=True);o+=r.stdout;ok&=r.returncode==0
        if r.returncode: err=r.stderr.strip().split('\n')[-1]
    open('%s/%s.log'%(OUT,n),'w').write(o)
    if not ok: k,m=0,'STOPPED: '+err
    elif s is None: k,m=1,'ran ; last line: '+o.strip().split('\n')[-1][:230]
    else: k,m=compare(o,open(S+'/'+s).read())
    bad+=k==0;print('%-13s %5.0f s   %-62s %s'%(n,time.time()-t0,t,m),flush=True)
print('outputs in',OUT,';','ALL AGREE' if not bad else '%d DO NOT AGREE'%bad);sys.exit(bad>0)
