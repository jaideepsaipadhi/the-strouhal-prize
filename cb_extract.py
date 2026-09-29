import sys,os,math
sys.argv=['x','43.0']
src=open('/root/cyl/farzone_rig.py').read().split("if __name__=='__main__':")[0]
exec(src)
print('a1 =',a1,' msrc =',msrc)
u=Ua['uinf']
print('Ua[uinf] monomials:', [(float(c),float(e)) for c,e in u.t])
for c,e in u.t:
    if abs(float(e)+0.5)<1e-9: print('  ||f0||_inf = %.6f'%(float(c)/a1))
w=Ua.get('winf') or Ua.get('ominf')
print('Ua keys:', list(Ua.keys()))
