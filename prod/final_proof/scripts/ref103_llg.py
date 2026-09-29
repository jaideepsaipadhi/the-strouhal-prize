import sys; sys.path.insert(0,'/root/cyl/prod/final_proof/scripts')
sys.argv=[sys.argv[0]]
import r101_nk as Q, pt_slot as P, math
r=Q.R.run(1.0,290,'SP1'); W=Q.rows_w(290); sgt,_=Q.Sgt_w(r)
f1=99.0063; f264=1.42109
for Llg in (0.01,0.01*f1,0.1,0.1*f1):
  for CT0,Ex0 in ((W['C_TA'],40.2),(300.,5.29)):
    pr=[]
    for e in (1e-6,1e-5,1e-4):
      v=Q.base_vals(r,W,e,CT0*f264,Ex0*f1,sgt); v=dict(v,L_lg=Llg); pr.append(Q.perron(v,False))
    es=Q.bis(lambda x: Q.perron(dict(Q.base_vals(r,W,x,CT0*f264,Ex0*f1,sgt),L_lg=Llg),False)<1,-12,-1)
    print(Llg,CT0,Ex0,["%.3g"%p for p in pr],es)
# wider collar kappa
import mpmath as mp
for r2 in (100,101,110,150,1000):
  print('r2',r2,[float(P.kappa_ext(m,98,99,r2)) for m in (1,2,10)])
