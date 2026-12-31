"""914: table and total of the guaranteed bounds from the logs of rig9.py, far9.py, ends914.py.    sum914.py PREFIX FARLOG ENDSLOG      (logs PREFIX.*.log)"""
import sys,glob,re
B={};X={};hi={}
up=lambda s:0. if float(s)==0 else float(s)*(1+.5*10.**-len(s.split('e')[0].partition('.')[2])/abs(float(s.split('e')[0])))              # the logs contain rounded numbers: largest number that is printed like this
for f in glob.glob(sys.argv[1]+'.*.log'):
    t=open(f).read()
    for m in re.finditer(r'k=\s*(\d+): guaranteed bound (\S+) = main part (\S+) .*?E (\S+) , defect (\S+) , outside (\S+) , end (\S+) , swirl (\S+)\n\s+error of the data on the axis: (\S+)',t): k=int(m[1]);B[k]=[up(v) for v in m.groups()[1:]]
    m=re.search(r'products only\): (.*)',t)
    if m: hi={int(a):max(up(b),hi.get(int(a),0)) for a,b in (p.split(':') for p in m[1].split())}
far=open(sys.argv[2]).read();m=re.search(r'axis force (\S+) , transverse part (\S+) , lower order (\S+)',far);F0=sum(up(v) for v in m.groups());Fk={int(a):up(b) for a,b in re.findall(r'harmonic (\d+) beyond .*?dual norm <= (\S+)',far)}
J={int(a):up(b) for a,b in re.findall(r'harmonic (\d+), r = .*?residual at most (\S+)',open(sys.argv[3]).read())}
print('| k | main part | remainder E | defect | outside | end | axis data | jumps, far wake | bound |');tot=0
for k in sorted(B):
    b=B[k];e=J.get(k,0)+(F0 if k==0 else Fk.get(k,0));t=b[0]+b[7]+e;tot+=t*t;print('| %d | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | **%.2e** |'%(k,b[1],b[2],b[3],b[4],b[5]+b[6],b[7],e,t))
h=sum(v*v for v in hi.values())**.5;print('harmonics %d..%d : %.2e'%(min(hi),max(hi),h));print('missing harmonics:',[k for k in range(18) if k not in B]);print('groups: '+' ; '.join('%d-%d: %.2e'%(a,b,sum((B[k][0]+B[k][7])**2 for k in range(a,b+1) if k in B)**.5) for a,b in ((0,0),(1,1),(2,2),(3,5),(6,8),(9,11),(12,14),(15,17))));print('TOTAL: |F| <= %.3e'%((tot+h*h)**.5))
