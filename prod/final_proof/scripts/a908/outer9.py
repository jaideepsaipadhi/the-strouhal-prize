"""913: the part of the residual outside the splines, in momentum form:  F_k(z) = - int_{r>R_k} f_k . grad zeta dA ,  f_k = sum_l u_l om_{k-l} ,  |F_k| <= ( 4 int_{half plane, r>R_k} |f_k|^2 dA / C0 )^(1/2) |z| ,  for the harmonics k >= 1 (R_k = end of harmonic k, R_k = 1 beyond the last harmonic of the orbit).
 usage: outer9.py KSET nxi hs   on the mesh of group A ; env OTH = all files, WAKE, ENDS = 'k:r,...'"""
import sys,os;_a=sys.argv[1:];sys.argv=['orb9.py',_a[0],_a[1],_a[2],'0','/dev/null'];os.environ.setdefault('KB','1');os.environ.pop('EPS',None);os.environ['KENDS']='';exec(open('orb9.py').read().split("if __name__=='__main__':\n    Q0=")[0])
Q0=np.load(os.environ['WAKE'])['q'].astype(float);EN={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')};KL=2*KX;S=np.zeros(KL+1);t1=time.time();mx=np.zeros(KL+1)
for e0 in range(0,ne,CHK_):
    e1=min(ne,e0+CHK_);s=slice(e0*NQ,e1*NQ);V,_,_=total(e0,e1,{},Q0);r=G.r[s,0];dA=G.dA[s]
    for k in range(1,KL+1):
        m=r>EN.get(k,1.)
        if not m.any(): continue
        a=b=0.
        for l in range(-KX,KX+1):
            if abs(k-l)<=KX: w=gg(V[2],k-l)[m];a=a+gg(V[0],l)[m]*w;b=b+gg(V[1],l)[m]*w
        S[k]+=(4*(abs(a)**2+abs(b)**2)*dA[m]).sum()/.002;mx[k]=max(mx[k],abs(a).max())
log('outside the splines, harmonics 1..%d: '%KL+' '.join('%d:%.1e'%(k,S[k]**.5) for k in range(1,KL+1)));log('all: %.2e  (%.0fs)'%(S.sum()**.5,time.time()-t1))
