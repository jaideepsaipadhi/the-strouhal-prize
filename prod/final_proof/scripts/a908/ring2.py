import sys;exec(open('ring.py').read().split("def rows(f,r,w,L):")[0])
import gal_bc as gb
# jumps at r=48 of om, om_r (one-sided Chebyshev fits) and of the tangential momentum  T = i k Om u_t + (om u_r) - nu om_r, by |m| bands
x=.25*(1-np.cos(np.pi*(np.arange(12)+.5)/12));fi,fo=inner(48-x),outer(48+x);ch=np.polynomial.chebyshev
def end(F,s):
    sh=F.shape;c=ch.chebfit(x/.25-1,F.reshape(-1,sh[-1]).T,9);v=ch.chebval(-1.,c);d=ch.chebval(-1.,ch.chebder(c))/.25*s;return v.reshape(sh[:-1]),d.reshape(sh[:-1])
o={}
for nme,f,s in (('in',fi,-1.),('out',fo,1.)):
    p2=gf.product(f[2],f[0],KO,M,real=True);kv=1j*np.arange(-KO,KO+1)[:,None,None];o[nme]=dict(ur=end(f[0],s)[0],ut=end(f[1],s)[0],om=end(f[2],s)[0],omr=end(f[2],s)[1],p2=end(p2,s)[0]);q=o[nme];q['T']=Om*kv[:,:,0]*q['ut']+q['p2']-nu*q['omr'];q['a']=Om*kv[:,:,0]*q['ut'];q['b']=-nu*q['omr']
am=abs(m)
for nme in ('ur','ut','om','omr','a','p2','b','T'):
    print('%4s'%nme,' | '.join('k%d '%k+' '.join('%.0e'%np.linalg.norm((o['in'][nme]-o['out'][nme])[KO+k][(am>=a)&(am<b_)]) for a,b_ in ((0,4),(4,16),(16,64),(64,273))) for k in (0,1,2,3,5,7)))
print('individual orders m=0..5, k=1,3,5:  T_in | T_out | jump of om | jump of u_t')
for k in (1,3,5):
    for mm in range(6): print('k%d m%d  %.1e %.1e | %.1e %.1e | %.1e | %.1e'%(k,mm,*[v for s in ('in','out') for v in (o[s]['T'][KO+k,M+mm].real,o[s]['T'][KO+k,M+mm].imag)],abs(o['in']['om']-o['out']['om'])[KO+k,M+mm],abs(o['in']['ut']-o['out']['ut'])[KO+k,M+mm]))
print('by order: value inside -> jump, for om_r and om (closure uses om_r - X om):')
for k in (1,3,5): print('k%d '%k+' | '.join('m%d om_r %.2e jump %.1e, om jump %.1e, p2 jump %.1e'%(mm,abs(o['in']['omr'][KO+k,M+mm]),abs((o['in']['omr']-o['out']['omr'])[KO+k,M+mm]),abs((o['in']['om']-o['out']['om'])[KO+k,M+mm]),abs((o['in']['p2']-o['out']['p2'])[KO+k,M+mm])) for mm in (0,1,2,4,8,16)))
