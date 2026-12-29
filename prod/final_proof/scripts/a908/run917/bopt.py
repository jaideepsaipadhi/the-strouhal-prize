import os,subprocess,sys
def run(k):
    T=dict(oscT=.0123,oscF=.0037,uz=.135,u2z=.0027,umax=2.31,Xt=2770,Ce=13,E=9.,z4=218.8,Dd=7.17e4,j2=32.3,KS=.028,R700=1400,H=1.,p1=.676,lam=.03,ca=1.265)
    fb,fn=k.pop('fb',1.13),k.pop('fn',1.24);B=dict(end=1600,f2=7.2,side1=8.7,side2=6.3,yA2=.16,T12=7.5,Rt=.048,nuT=2.4);E=dict(T11=14000,T11y=110,a=7e6,b=4.5e5,da=10,db=1.3);N=dict(a1=1.6e6,b1=1.1e5,d1=500,A2=350,MX=3e7)
    for D,f in ((B,fb),(E,1.002),(N,fn)):
        for q in D: T[q]=k.pop(q,D[q])*f
    T.update(k);s=','.join('%s:%.6g'%kv for kv in T.items());return subprocess.run(['python3','close18.py'],env=dict(os.environ,T=s),capture_output=True,text=True).stdout.split('\n')[0],s
if __name__=='__main__':
    os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
    near=dict(a1=1.7e6,b1=1.2e5,d1=600,A2=900,MX=7e7);eta=dict(T11=22000,T11y=250,a=1e7,da=20,db=1.3,b=4.5e5);box=dict(nuT=8,Rt=.12,T12=16,end=2000,f2=10,yA2=.3)
    print('now',run({})[0]);print('near',run(dict(near))[0]);print('eta',run(dict(eta))[0]);print('box',run(dict(box))[0]);print('all',run({**near,**eta,**box})[0])
    for q,v in dict(side1=12,side2=9,end=2400,f2=14,nuT=12,Rt=.2,T12=25,T11=30000,a=1.3e7,b=6e5,MX=1e8).items(): print('   all +',q,v,run({**near,**eta,**box,q:v})[0])
