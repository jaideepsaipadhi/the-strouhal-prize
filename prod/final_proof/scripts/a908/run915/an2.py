import numpy as np
np.set_printoptions(precision=3,linewidth=220)
q=np.load('/tmp/w915/dumpA.npz');T=q['T0'][:,:,0];U=q['U0'][:,:,0][:,:,:9];R=q['Rl'];wt=q['wt'];CR=3e9;od=np.array([0,1,1,2,2,3,3,4,4]);us=abs(U[(R>.7*CR)&(R<1.4*CR)]).max((0,1))
for r0,r1 in ((4e9,1.2e10),(6e9,2e10),(6e9,8e10)):
    for SG in (1e-1,1e-2,1e-3,1e-4):
        m=(R>r0)&(R<r1);W=(wt[m]*(R[m]/r0))[:,None]
        for i in (0,1,5):
            Am=abs(T[(R>.01*CR)&(R<.1*CR),:,i]).max();a_=Am*.1**od;cs=a_/us;A0=(U[m]*W[:,:,None]).reshape(-1,9);b0=-(T[m][:,:,i]*W).ravel();p=np.linalg.lstsq(np.r_[A0/(SG*Am),np.diag(us/a_)]*cs,np.r_[b0/(SG*Am),0*a_],rcond=1e-15)[0]*cs;D=T[:,:,i]+U@p
            print('fit %.0e-%.0e SG %.0e sol %2d: p.us/a_ %s  left %s'%(r0,r1,SG,i,p*us/a_,' '.join('%.0e:%.1e'%(r,abs(D[int(np.argmin(abs(R-r)))]).max()/Am) for r in (1e8,1e9,3e9,6e9,1e10,2e10,4e10,8e10,1.6e11))))
