# K(d,n) = sup { |p(x)| : deg p <= d , |p| <= 1 at the n Gauss points , |x| <= 1 }
import numpy as np
from numpy.polynomial.legendre import leggauss,legvander
from scipy.optimize import linprog
for n in (20,24,28):
    g,_=leggauss(n);o=[]
    for d in (9,11,13,15,17,19,21,23):
        if d>=n: continue
        A=legvander(g,d);best=0
        for x in np.r_[1.,np.linspace(.9,1,9)[:-1]]:
            v=legvander(np.array([x]),d)[0];r=linprog(np.zeros(2*n)+1,A_eq=np.c_[A.T,-A.T],b_eq=v,bounds=(0,None),method='highs');best=max(best,r.fun)
        o.append('%d:%.2f'%(d,best))
    print(n,' '.join(o))
