"""Crude local bound: ||J[K,F](x)||_s <= 2^e A_F x^{-e} * I, I = ∫_0^∞ ||∂^m K(t)||_a dt (quadrature tables), per option min."""
import sys, os, math, json, numpy as np
n=int(sys.argv[2]); os.environ.setdefault('XI','0.2')
exec(open('/root/cyl/fz_osc.py').read().rsplit("if __name__=='__main__':",1)[0])
MODE='lin'; x0=1e14; X0=math.sqrt(1+x0*x0)
def Iint(name,m,a,E=False):
    v=kvals(name,'L',m,a); t=TT
    if E: v=v*np.exp(-t)
    # small-t: extend below table by power law t^s (s from first two points), integrate exactly
    s=math.log(v[1]/v[0])/math.log(t[1]/t[0]); lo=v[0]*t[0]/(s+1) if s>-1 else math.inf
    return lo+np.trapezoid(v,t)
def Ikind(name,kind,E):
    v=tab(name,0,{'L2y':3,'L2yy':4}[kind]); t=TT
    if E: v=v*np.exp(-t)
    return v[0]*t[0]+np.trapezoid(v,t)
def Iyy(k,coef,Fm,E):
    return 0.
tot=0
for fld,typ,s_,sig in COMP:
    comp=0
    for J,k,Fn,E in TERMS[fld]:
        best=math.inf; bo=None
        for opt in _opts(typ,s_):
            val=0
            PCS=_pieces(k,Fn,typ,opt,bool(E))
            if typ=='yy':
                I3=[Ikind(k,'L2yy',bool(E)),Ikind(k,'L2y',bool(E)),Iint(k,0,1,bool(E))]
                val=sum(c_*I_*sum(c*X0**(e+sig) for c,e in Fm.t) for I_,(_,_,Fm,c_) in zip(I3,PCS))
                best=min(best,val); continue
            for (kv,km),kl,Fm,coef in PCS:
                if typ=='yy':
                    I=Iyy(k,coef,Fm,bool(E)); val+=I; continue
                a,b,mk,mf=opt; I=Iint(k,mk,a,bool(E))
                val+=coef*I*sum(c*X0**(e+sig) for c,e in Fm.t)   # sup at x0 (checked exponents<=-sig below)
            if val<best: best,bo=val,(opt, val)
        comp+=best
        if best>1e-4 and typ!='yy': print('   ',fld,typ,s_,J,k,Fn,E,'opt',bo[0],f'{best:.3g}', 'I=',f'{Iint(k,bo[0][2],bo[0][0],bool(E)):.4g}')
    if typ!='yy' and fld in 'uv':
        kind={'L':'inf' if s_==inf else 's','dL':'d'}[typ]; comp+=local(fld,kind).ev(X0)*X0**sig
    print(fld,typ,s_,f'{comp:.3g}'); tot+=comp if comp==comp else 0
print('crude l_osc',n,tot)
