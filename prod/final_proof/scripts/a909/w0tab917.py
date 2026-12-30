# w_0 = delta (p eps + eps_0) , smallest value over theta, for r > 200
import os,sys,numpy as np;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import form
t=np.load('/tmp/w917/W_xy.npz')['t'];ra=np.unique(t[:,0]);r=np.unique(np.r_[ra[ra>200],t[:,1][t[:,1]>200]]);th=np.linspace(0,np.pi,721);o=[]
for a in ra[ra>200]:
    k=np.where(t[:,0]==a)[0];b=t[k[0],1];rr=np.geomspace(a,b*(1-1e-12),5);m=1e99
    for q in rr:
        e=form.eps(np.array([q]),th[None])[0]*np.ones((1,len(th)));p=np.zeros(len(th))
        for i in k: s=(th>=t[i,2]-1e-12)&(th<=t[i,3]+1e-12);p[s]=np.where(p[s]>0,np.minimum(p[s],t[i,4]),t[i,4])
        w=form.DEL*(p*e[0]+form.eps2(np.array([q]),th[None])[0]*np.ones(len(th)));m=min(m,float(np.min(w)))
    o.append((a,b,m,form.DEL*float(form.eps2(np.array([a]),th[None])[0].min() if np.ndim(form.eps2(np.array([a]),th[None])[0]) else form.eps2(np.array([a]),th[None])[0]),float(p.min()),float(e.min())))
o=np.array(o);print('DEL',form.DEL);print(o[::12].round(4));np.save('/tmp/w917/n/w0tab.npy',o)
