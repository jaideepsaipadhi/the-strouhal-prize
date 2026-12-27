import re,sys,subprocess,os
src=open('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/far912.py').read()
base=dict(bXX=1.49e5,R=.033,La=2,Ce=4.6,mu2=6.65,j2=264**.5,m_=120**.5,cX=1664.,E=6.9)
import io,contextlib
def run(fc=1.,**kw):
    v=dict(base);v.update(kw);s=src.replace("mu2,j2,m_,cX,E=6.65,264**.5,120**.5,1664.,6.9","mu2,j2,m_,cX,E=%r,%r,%r,%r,%r"%(v['mu2'],v['j2'],v['m_'],v['cX'],v['E']))
    s=s.replace("c=read(sys.argv[1])","c={k:FC*w for k,w in read(sys.argv[1]).items()}")
    sys.argv=['far912.py','const912_final.log',str(v['bXX']),str(v['R']),str(v['La']),str(v['Ce'])];o=io.StringIO()
    with contextlib.redirect_stdout(o): exec(s,{'__name__':'__main__','FC':fc})
    l=o.getvalue().split('\n')[0];return l[l.index('p ='):][:230]
print('base      ',run())
for nm,kw in (('bXX x1.5',dict(bXX=2.24e5)),('R=.2',dict(R=.2)),('cX x2',dict(cX=3328.)),('mu2 x4',dict(mu2=26.6)),('j2 x2.5',dict(j2=40.)),('m x2',dict(m_=22.)),('E x2,Ce x2',dict(E=13.8,Ce=9.2)),('const912 x1.5',dict(fc=1.5)),('const912 x2',dict(fc=2.)),('all: bXX x1.2,R .15,cX 1.5,mu2 13,j2 25,m 16,E 10,Ce 7,c912 x1.4',dict(bXX=1.79e5,R=.15,cX=2500.,mu2=13.3,j2=25.,m_=16.,E=10.,Ce=7.,fc=1.4))): print('%-10s'%nm,run(**kw),flush=True)
print('--- all constants times f')
for f in (1.,1.25,1.5,1.75,2.,2.5,3.): print('f=%.2f '%f,run(fc=f,bXX=1.49e5*f,R=min(.045*f,.3),cX=1664.*f,mu2=6.65*f*f,j2=16.25*f,m_=10.95*f,E=6.9*f,Ce=4.6*f),flush=True)
