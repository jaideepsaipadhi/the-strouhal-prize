"""908: the count of gform.py on the complete test space (net swirl included), bordered elimination.   usage: gswirl.py KH nxi hs eta      env as gform.py ; RA"""
import sys;exec(open('gform.py').read().split("if __name__=='__main__':")[0]);exec(open('swirlj.py').read())
neg,mn,pos,fac,tt=eliminate(True)
for ra in [float(v) for v in os.environ.get('RAS','2').split(',')]:
    RA=ra;B,Qcc,_,_=border();Y=np.array([solve(fac,B[:,q].copy()).ravel() for q in range(nc)]).T;Sc=Qcc-B.T@Y;w=np.linalg.eigvalsh(.5*(Sc+Sc.T));log('RA %g: negative directions without swirl %d ; swirl block: diagonal '%(RA,neg.sum())+' '.join('%.3f'%v for v in np.diag(Qcc))+' ; Schur complement eigenvalues '+' '.join('%.3f'%v for v in w)+' ; total %d  (%.0fs)'%(neg.sum()+(w<0).sum(),tt))
