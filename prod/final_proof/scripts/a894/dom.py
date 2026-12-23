"""is the slow mode the time-shift direction?  compare U with d(orbit)/dt in the H1 inner product; also <w, F_grid> for the g1 discretisation residual, seen through g1->g4 is not available here"""
from space import *
K=13;S=Space(K);U=np.load('/tmp/b894/mode_K13.npz')['U'][:-1];z=np.load('/tmp/b894/orbit_K13.npz');c=z['c'];kk=np.arange(-K,K+1)[:,None,None];Om=float(z['Om']);G=S.gram('H1')+S.gram('W')
d=S.proj(1j*kk*Om*c);n=lambda a:S.norm(G,a);ip=np.vdot(U,S.gapply(G,d)).real;print('|orbit_t|_X %.3e  cos(U, orbit_t) = %.3f'%(n(d),ip/n(U)/n(d)))
o=S.proj(c);o2=o.copy();o2[S.sl(0)]=0;ip=np.vdot(U,S.gapply(G,o2)).real;print('cos(U, oscillating part) = %.3f'%(ip/n(U)/n(o2)))
