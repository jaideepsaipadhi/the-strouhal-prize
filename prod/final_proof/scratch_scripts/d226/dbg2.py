import sys, time, os
os.environ['NG']='20'; sys.argv=['arb226.py']; __file__='/root/cyl/prod/final_proof/scripts/arb226.py'
exec(open(__file__).read().replace("if __name__ == '__main__':", "if False:"))
ctx.prec=640
B=bessel_block(arb(7680)); x=float(B['x'].mid()); print('x',x)
for a,b,w in clip(ucells,'Uinf_G',1.0,37.0):
    if a>1+80/x: break
    A0=B['iS0'](a,b); Bq=B['iS2'](a,b); fa=B['ev'](a)
    if not (A0.rad()<1e-10 and Bq.rad()<1e-10): print(a, A0, Bq, fa[0], fa[1]); break
print('done')
xz=1+80/x; SPF=B['supY'](xz); print('SPF',SPF[0].str(5),SPF[1].str(5))
for a,b,w in clip(ucells,'Uinf_G',1.0,37.0)[:3]:
    Uc=min(up(w),gint(b)); print(a,b,Uc.str(5), up(w).str(5), gint(b).str(5))
