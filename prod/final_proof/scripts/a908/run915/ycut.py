# how much of the functionals (nu int (chi om_i)^2, all harmonics) lies outside |y| = Y (smooth cut between Y and 3Y in ln y), and the largest contribution weighted with beta
import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
os.environ['KB']='2'
from flow9 import ModeFun9
from numpy.polynomial.legendre import leggauss
M=ModeFun9(['/tmp/w915/mA.npz','/tmp/w915/mF.npz'],'/tmp/w908/gmodes_f5.npz');nu=.04;gx,gw=leggauss(6)
re=np.r_[np.exp(np.linspace(0,np.log(10147.),90))];tot=0.;cut={Y:0. for Y in (30,60,100,150,200,300,500,1000)};bins={}
for a,b in zip(np.log(re[:-1]),np.log(re[1:])):
    rho=(a+b)/2+(b-a)/2*gx;r=np.exp(rho);tk=np.r_[0,np.geomspace(.02/np.sqrt(r[0]),np.pi,40)];th=np.concatenate([(u+v)/2+(v-u)/2*gx for u,v in zip(tk[:-1],tk[1:])]);wt=np.concatenate([(v-u)/2*gw for u,v in zip(tk[:-1],tk[1:])])
    F=M(np.repeat(r,len(th)),np.tile(th,6),11).reshape(6,len(th),6,11,35)[:,:,0]              # nu chi om r^2/r^2 : density of psi_rr ; F = nu chi om_i
    q=2*((F/nu)**2).sum(2)*nu*r[:,None,None]**2*wt[None,:,None]*((b-a)/2*gw)[:,None,None];y=r[:,None]*np.sin(th);tot=tot+q.sum((0,1))
    for Y in cut: x=np.clip(np.log(np.maximum(y,1e-9)/Y)/np.log(3.),0,1);be=x**3*(10-15*x+6*x*x);cut[Y]=cut[Y]+(q*be[:,:,None]**2).sum((0,1))
np.set_printoptions(precision=2,linewidth=200);print('total (V-norm squared of chi om_i, half plane doubled)',tot)
for Y in cut: v=cut[Y];print('Y=%d: largest part outside %.2e (mode %d) ; times beta: largest %.2e (mode %d), sum %.2e'%(Y,v.max(),v.argmax(),(v*M.beta).max(),(v*M.beta).argmax(),(v*M.beta).sum()))
