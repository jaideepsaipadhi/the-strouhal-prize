import sys; sys.argv=['x','43','1']
exec(open('/root/cyl/fz_osc.py').read().rsplit("if __name__=='__main__':",1)[0])
MODE='lin'; x0=1e13
edges=[x0,x0*(1+1e-8),x0*(1+1e-4),x0*1.02,x0*10,x0*900]
for J,k,Fn,E in TERMS['v']:
    vals=[Jcell(J,k,Fn,'dL',r,a,b,x0,bool(E))*math.sqrt(1+b*b)**(1.5-1/(2*r)-xi) for a,b in zip(edges[:-1],edges[1:])]
    print(J,k,Fn,E,[f'{v:.2g}' for v in vals], 'tail', f"{Jtail(J,k,Fn,'dL',r,x0,x0*1e3,1.5-1/(2*r)-xi,bool(E)):.2g}")
L=local('v','d'); print('local d', L.sup(x0,x0*2)*x0**(1.5-1/(2*r)-xi), [ (f'{c:.2g}',round(a,3)) for c,a in L.t if a>-(1.5-1/6-0.05)-0.01])
