import sys
s=open('a5_border.py').read(); cut=s.index('res = {}')
code=s[:cut]+'''
nrm=np.linalg.norm
def study(phi_, tag):
    Vn=V.copy(); Vn[2]=phi_
    Jb=np.block([[Ap,U],[Vn,C]]); Ji=np.linalg.inv(Jb); sJ=sla.svdvals(Jb)
    G=np.zeros((n,3)); G[:,2]=u
    Ah=Ap+G@Vn; W=np.linalg.solve(Ah,U+G@C); Sh=C-Vn@W; Ahi=np.linalg.inv(Ah)
    a=nrm(Ahi,2); b=nrm(W,2); Si=np.linalg.inv(Sh); VP=nrm(Vn@Ahi,2); g=nrm(G,2)
    VW=nrm(Vn@W,2); si=nrm(Si,2); ff=a+b*si*VP; fb=b*(1+si*(1+VW)); bf=si*VP; bb=si*(1+VW)
    ex=[nrm(Ji[:n,:n],2),nrm(Ji[:n,n:],2),nrm(Ji[n:,:n],2),nrm(Ji[n:,n:],2)]; print('   exact blocks ff fb bf bb: '+' '.join('%.2e'%v for v in ex))
    bound=np.sqrt(max(ff,fb)**2+max(bf,bb)**2)*1.4142
    print("%s: cos(phi,t)=%.3f sigma_min(Jb')=%.3e ‖Jb'^-1‖=%.3e | Shat svals %s | a=%.3e b=%.3e ‖V Ahat^-1‖=%.3e | blocks ff %.2e fb %.2e bf %.2e bb %.2e | bound ‖M^-1‖<=%.3e (x%.2f)"%(
      tag, abs(phi_@t)/(nrm(phi_)*nrm(t)), sJ[-1], nrm(Ji,2), " ".join("%.3e"%v for v in sla.svdvals(Sh)), a, b, VP, ff, fb, bf, bb, bound, bound/nrm(Ji,2)), flush=True)
study(phi, "current Im<w1/|w1|^2,w1>")
study(t/(t@t), "t/|t|^2 (all k)")
tt=np.zeros(n); o1=slice(D['off'][1],D['off'][1]+D['sz'][1]); tt[o1]=t[o1]; 
'''
exec(compile(code,'x','exec'))
