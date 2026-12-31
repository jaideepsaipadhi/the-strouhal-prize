"""923: total of the residual of the flow from the output of 914 (bounds914.txt), with the terms on the circles r = R_k of 923 (join0.py for harmonic 0, joink.py for 1 to 3).
 The numbers of the logs are rounded: each is replaced by the largest number that is printed like this (function up, as in sum914.py).      usage: total923.py bounds914.txt join0.log joink.log"""
import sys,re
up=lambda s:0. if float(s)==0 else float(s)*(1+.5*10.**-len(s.split('e')[0].partition('.')[2])/abs(float(s.split('e')[0])))
t=open(sys.argv[1]).read();B={};hi={}
for m in re.finditer(r'k=\s*(\d+): guaranteed bound (\S+) = main part (\S+) .*?E (\S+) , defect (\S+) , outside (\S+) , end (\S+) , swirl (\S+)\n\s+error of the data on the axis: (\S+)',t): B[int(m[1])]=up(m[2])+up(m[9])
for m in re.finditer(r'products only\): (.*)',t):
    for p in m[1].split(): a,b=p.split(':');hi[int(a)]=max(up(b),hi.get(int(a),0))
j=open(sys.argv[2]).read();price=up(re.search(r'price of the correction outside \(Lemma 1 of 914\): (\S+)',j)[1]);crude=up(re.search(r'dual norm of harmonic 0: (\S+)',j)[1]);fine=up(re.search(r'contribution to the dual norm: (\S+)',j)[1])
cir=re.findall(r'contribution to the dual norm (\S+)',open(sys.argv[3]).read());extra={0:4e-13+price+crude,1:2.2e-12+1e-12+up(cir[0]),2:2.6e-15+1e-12+up(cir[1]),3:4.2e-17+1e-12+up(cir[2])}
tot=0;G={}
for k in sorted(B):
    v=B[k]+extra.get(k,0);tot+=v*v;print('harmonic %2d : %.4e%s'%(k,v,'   (of this %.2e from the circle and from the far wake)'%extra[k] if k in extra else ''))
h=sum(v*v for v in hi.values());tot+=h;V=lambda a,b:sum((B[k]+extra.get(k,0))**2 for k in range(a,b+1))**.5
print('missing harmonics:',[k for k in range(18) if k not in B],'; groups: '+' ; '.join('%d-%d: %.4e'%(a,b,V(a,b)) for a,b in ((6,8),(9,11),(12,14),(15,17)))+' ; %d-%d: %.4e'%(min(hi),max(hi),h**.5))
import math
c3=lambda v:math.ceil(v*1e11)/1e3;tab=[c3(B[k]+extra.get(k,0)) for k in range(6)]+[c3(V(a,b)) for a,b in ((6,8),(9,11),(12,14),(15,17))]+[c3(h**.5)];print('table of the paper (units 1e-8, rounded up):',' '.join('%.3f'%v for v in tab),'; root of the sum of the squares of these numbers: %.4f'%sum(v*v for v in tab)**.5)
print('TOTAL: |F| <= %.4e  (with the better inequality for the circle of harmonic 0: %.4e)'%(tot**.5,(tot-(B[0]+extra[0])**2+(B[0]+extra[0]-crude+fine)**2)**.5))
