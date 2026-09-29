import sys; sys.argv=['x','43','1']
exec(open('/root/cyl/fz_osc.py').read().rsplit("if __name__=='__main__':",1)[0])
MODE='lin'; x0=1e13
for fld,typ,s_,sig in [('v','L',inf,1-phi),('w','dL',inf,1.5),('v','dL',r,1.5-1/(2*r)-xi)]:
    for J,k,Fn,E in TERMS[fld]:
        v=Jcell(J,k,Fn,typ,s_,x0*1.5,x0*1.53,x0,bool(E))*math.sqrt(1+(1.53*x0)**2)**sig
        print(fld,typ,J,k,Fn,E,f'{v:.3g}')
for nm in ['K1','K5','K9','K10','K11','K13','K6','K7']:
    i=[0,60,150,250]; print(nm,[(f"{TT[j]:.1e}",f"{T[nm]['0'][j][0]:.3g}") for j in i])
