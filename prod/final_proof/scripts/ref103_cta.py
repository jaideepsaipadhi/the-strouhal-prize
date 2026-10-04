import sys; sys.path.insert(0,'/root/cyl/prod/final_proof/scripts'); sys.argv=[sys.argv[0]]
import r101_nk as Q
r=Q.R.run(1.0,290,'SP1'); W=Q.rows_w(290); sgt,_=Q.Sgt_w(r)
for CT0 in (708.,2584.,4619.,8963.):
  for Ex0 in (40.2,5.29):
    for Llg in (0.01,0.99):
      f=lambda e: Q.perron(dict(Q.base_vals(r,W,e,CT0*1.42109,Ex0*99.0063,sgt),L_lg=Llg),False)
      print(CT0,Ex0,Llg,["%.3g"%f(e) for e in (1e-7,1e-6,1e-5)],Q.bis(lambda x:f(x)<1,-12,-1))
for e in (1e-6,1e-5):
  v=Q.base_vals(r,W,e,2584*1.42109,40.2*99.0063,sgt)
  print('Llg_eff thr',e,Q.bis(lambda x:Q.perron(dict(v,L_lg=x),False)<1,-5,1))
